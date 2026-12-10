#!/usr/bin/env python3
"""Step 1e: Fast VizieR-CfA Radio Cross-Checks, Bright G~16 Negative Controls,
and Gaia DR4 vari_summary + EPOCH_PHOTOMETRY Lomb-Scargle Analysis.
"""
import io
import os
import astropy.coordinates as coord
import astropy.units as u
import numpy as np
import pandas as pd
import requests
from astropy.timeseries import LombScargle

from pathlib import Path

WORKDIR = str(Path(__file__).resolve().parent)
VIZIER_CFA = "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv"
GAIA_TAP = "https://gea.esac.esa.int/tap-server/tap/sync"
GAIA_DL = "https://gea.esac.esa.int/data-server/data"
IRSA_TAP = "https://irsa.ipac.caltech.edu/TAP/sync"


def query_vizier_cfa(cat_id: str, ra: float, dec: float, radius_arcsec: float = 15.0) -> pd.DataFrame:
    params = {
        "-source": cat_id,
        "-c": f"{ra:.6f} {dec:+.6f}",
        "-c.rs": str(radius_arcsec),
        "-out.max": "50",
        "-out.all": "1",
    }
    r = requests.get(VIZIER_CFA, params=params, timeout=20)
    r.raise_for_status()
    lines = [l for l in r.text.splitlines() if l.strip() and not l.startswith("#")]
    if len(lines) < 4:
        return pd.DataFrame()
    # VizieR TSV: row 0 = header, row 1 = units, row 2 = --- dashed separator, row 3+ = data
    hdr = lines[0].split("\t")
    data_lines = lines[3:]
    if not data_lines:
        return pd.DataFrame()
    df = pd.read_csv(io.StringIO("\n".join([lines[0]] + data_lines)), sep="\t")
    return df


def fetch_radio_cfa(recs):
    cats = [
        ("VLASS_QL1", "J/ApJS/255/30/comp"),
        ("RACS_low", "J/PASA/38/58/catalog"),
        ("RACS_mid", "J/PASA/41/3/sources"),
        ("RACS_high", "J/PASA/42/38/sources"),
        ("FIRST", "VIII/92/first14"),
        ("NVSS", "VIII/65/nvss"),
        ("SUMSS", "VIII/81B/sumss212"),
    ]
    rows = []
    for cname, vcat in cats:
        hits_cat = 0
        for rec in recs:
            lbl = rec["label"]
            c0 = coord.SkyCoord(ra=rec["ra"] * u.deg, dec=rec["dec"] * u.deg)
            try:
                df = query_vizier_cfa(vcat, rec["ra"], rec["dec"], radius_arcsec=15.0)
                if len(df) == 0:
                    continue
                ra_c = next((c for c in df.columns if "RA" in c.upper()), None)
                de_c = next((c for c in df.columns if "DE" in c.upper()), None)
                if ra_c is None or de_c is None:
                    continue
                ra_v = pd.to_numeric(df[ra_c], errors="coerce")
                de_v = pd.to_numeric(df[de_c], errors="coerce")
                ok = ra_v.notna() & de_v.notna()
                df = df[ok].copy()
                if len(df) == 0:
                    continue
                seps = coord.SkyCoord(ra_v[ok].values * u.deg, de_v[ok].values * u.deg).separation(c0).arcsec
                for idx in range(len(df)):
                    d = df.iloc[idx].to_dict()
                    rows.append({
                        "target_label": lbl,
                        "survey": cname,
                        "sep_arcsec": round(float(seps[idx]), 2),
                        "ra": float(ra_v[ok].iloc[idx]),
                        "dec": float(de_v[ok].iloc[idx]),
                        "ftot_mJy": d.get("Ftot", d.get("Fint", d.get("S1.4", d.get("St", np.nan)))),
                        "fpeak_mJy": d.get("Fpeak", d.get("Fpk", d.get("Sp", np.nan))),
                        "name": str(d.get("CompName", d.get("ID", d.get("Name", d.get("FIRST", d.get("NVSS", "")))))),
                    })
                    hits_cat += 1
            except Exception as e:
                print(f"  [{cname} {lbl}] err: {str(e)[:60]}", flush=True)
        print(f"  [Radio {cname}] {hits_cat} matches", flush=True)
    if rows:
        out_df = pd.DataFrame(rows).sort_values(["target_label", "sep_arcsec"])
        out_df.to_csv(f"{WORKDIR}/catalogs/hephaistos_radio_vizier.csv", index=False)
        print("\n[Radio CfA Matches]:\n" + out_df.to_string(index=False), flush=True)


def append_bright_neg_controls():
    neg_path = f"{WORKDIR}/negative_controls.csv"
    neg = pd.read_csv(neg_path, dtype={"source_id": np.int64})
    if len(neg) >= 10:
        return
    q_g = """
    SELECT TOP 25 source_id, ref_epoch, ra, dec, pmra, pmdec, parallax, ruwe, phot_g_mean_mag, bp_rp
    FROM gaiadr4.gaia_source
    WHERE 1 = CONTAINS(POINT('ICRS', ra, dec), CIRCLE('ICRS', 78.44, -25.19, 3.0))
      AND phot_g_mean_mag BETWEEN 15.90 AND 16.55
      AND bp_rp BETWEEN 2.20 AND 2.65
      AND parallax BETWEEN 3.5 AND 8.0
      AND ruwe < 1.12
    """
    rg = requests.post(GAIA_TAP, data={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": q_g}, timeout=45)
    df_cand = pd.read_csv(io.StringIO(rg.text), dtype={"source_id": np.int64})
    added = []
    for r in df_cand.to_dict("records"):
        if int(r["source_id"]) in set(neg["source_id"]):
            continue
        qw = f"SELECT designation, ra, dec, w1mpro, w1sigmpro, w2mpro, w2sigmpro, w3mpro, w4mpro, w1snr, w2snr, w3snr, w4snr FROM allwise_p3as_psd WHERE CONTAINS(POINT('ICRS',ra,dec), CIRCLE('ICRS',{r['ra']:.6f},{r['dec']:.6f},0.0025)) = 1"
        rw = requests.post(IRSA_TAP, data={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": qw}, timeout=20)
        if rw.status_code != 200 or rw.text.lstrip().startswith("<"):
            continue
        wdf = pd.read_csv(io.StringIO(rw.text))
        if len(wdf) != 1:
            continue
        w = wdf.iloc[0]
        if pd.notna(w["w1snr"]) and w["w1snr"] > 25 and pd.notna(w["w2snr"]) and w["w2snr"] > 20 and (pd.isna(w["w3snr"]) or w["w3snr"] < 2.0) and (pd.isna(w["w4snr"]) or w["w4snr"] < 2.0):
            qg2 = f"SELECT COUNT(*) FROM gaiadr4.gaia_source WHERE 1=CONTAINS(POINT('ICRS',ra,dec), CIRCLE('ICRS',{r['ra']},{r['dec']},0.0042))"
            cnt = int(requests.post(GAIA_TAP, data={"REQUEST":"doQuery","LANG":"ADQL","FORMAT":"csv","QUERY":qg2}, timeout=20).text.splitlines()[1])
            if cnt == 1:
                r.update({f"wise_{k}": w[k] for k in ["designation","w1mpro","w2mpro","w3mpro","w4mpro","w1snr","w2snr","w3snr","w4snr"]})
                added.append(r)
                print(f"[Bright NegCtrl] DR4={r['source_id']} G={r['phot_g_mean_mag']:.2f} BP-RP={r['bp_rp']:.2f} W3snr={w['w3snr']}", flush=True)
                if len(added) >= 2:
                    break
    if added:
        pd.concat([neg, pd.DataFrame(added)], ignore_index=True).to_csv(neg_path, index=False)


def fetch_dr4_vari_and_epochs(recs):
    ids = ",".join(str(int(r["source_id"])) for r in recs)
    qvs = f"SELECT * FROM gaiadr4.vari_summary WHERE source_id IN ({ids})"
    try:
        rvs = requests.post(GAIA_TAP, data={"REQUEST":"doQuery","LANG":"ADQL","FORMAT":"csv","QUERY":qvs}, timeout=60)
        if rvs.status_code == 200 and not rvs.text.lstrip().startswith("<"):
            df_vs = pd.read_csv(io.StringIO(rvs.text), dtype={"source_id": np.int64})
            df_vs.to_csv(f"{WORKDIR}/catalogs/gaiadr4_vari_summary.csv", index=False)
            print(f"[DR4 vari_summary] {len(df_vs)} rows", flush=True)
    except Exception as e:
        print(f"[DR4 vari_summary] err: {str(e)[:80]}", flush=True)

    os.makedirs(f"{WORKDIR}/catalogs/dr4_epoch_phot", exist_ok=True)
    ep_summary = []
    for rec in recs:
        lbl = rec["label"]
        sid = int(rec["source_id"])
        out_csv = f"{WORKDIR}/catalogs/dr4_epoch_phot/{lbl}_{sid}.csv"
        if not os.path.exists(out_csv):
            try:
                r = requests.get(
                    GAIA_DL,
                    params={"ID": f"Gaia DR4 {sid}", "RETRIEVAL_TYPE": "EPOCH_PHOTOMETRY", "FORMAT": "csv"},
                    timeout=60,
                )
                if r.status_code == 200 and "mag" in r.text:
                    with open(out_csv, "w") as f:
                        f.write(r.text)
            except Exception as e:
                print(f"[DR4 EpochPhot {lbl}] err: {str(e)[:80]}", flush=True)
        if os.path.exists(out_csv):
            df_ep = pd.read_csv(out_csv)
            g_ep = df_ep[df_ep["band"] == "G"] if "band" in df_ep.columns else df_ep
            g_clean = g_ep[pd.notna(g_ep["mag"])].copy()
            if "rejected_by_photometry" in g_clean.columns:
                g_clean = g_clean[~g_clean["rejected_by_photometry"].astype(bool)]
            if len(g_clean) >= 10:
                t = g_clean["time"].values
                mag = g_clean["mag"].values
                merr = 1.0857 / np.clip(g_clean["flux_over_error"].values, 1.0, None) if "flux_over_error" in g_clean.columns else None
                ls = LombScargle(t, mag, merr)
                freq, power = ls.autopower(minimum_frequency=1.0 / 300.0, maximum_frequency=2.0)
                best_f = freq[np.argmax(power)]
                fap = float(ls.false_alarm_probability(power.max()))
                ep_summary.append({
                    "label": lbl, "source_id": sid, "n_g": len(g_clean),
                    "g_med": round(float(np.median(mag)), 4),
                    "g_std_mmag": round(float(np.std(mag) * 1000.0), 1),
                    "g_amp_p95_p05_mmag": round(float((np.percentile(mag, 95) - np.percentile(mag, 5)) * 1000.0), 1),
                    "ls_period_d": round(float(1.0 / best_f), 3),
                    "ls_power": round(float(power.max()), 3),
                    "ls_fap": float(fap),
                })
    if ep_summary:
        df_es = pd.DataFrame(ep_summary)
        df_es.to_csv(f"{WORKDIR}/catalogs/hephaistos_dr4_epoch_phot_summary.csv", index=False)
        print("\n[DR4 Epoch Photometry + Lomb-Scargle]:\n" + df_es.to_string(index=False), flush=True)


def main():
    dr4 = pd.read_csv(f"{WORKDIR}/catalogs/hephaistos_gaia_dr4.csv", dtype={"source_id": np.int64})
    recs = dr4.to_dict("records")
    fetch_radio_cfa(recs)
    append_bright_neg_controls()
    fetch_dr4_vari_and_epochs(recs)


if __name__ == "__main__":
    main()
