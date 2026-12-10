#!/usr/bin/env python3
"""Fetch solar BT-Settl M-dwarf grids from SVO, batch radio queries via TAPVizieR,
2 bright G~16 negative controls, and Gaia DR4 vari_summary + EPOCH_PHOTOMETRY.
"""
import io
import os
import astropy.coordinates as coord
import astropy.units as u
import numpy as np
import pandas as pd
import requests
from astropy.io.votable import parse_single_table
from astropy.timeseries import LombScargle

from pathlib import Path

WORKDIR = str(Path(__file__).resolve().parent)
TAPVIZIER = "https://tapvizier.cds.unistra.fr/TAPVizieR/tap/sync"
GAIA_TAP = "https://gea.esac.esa.int/tap-server/tap/sync"
GAIA_DL = "https://gea.esac.esa.int/data-server/data"
IRSA_TAP = "https://irsa.ipac.caltech.edu/TAP/sync"


def fetch_btsettl():
    out_dir = f"{WORKDIR}/calibs/bt_settl"
    os.makedirs(out_dir, exist_ok=True)
    r = requests.get(
        "http://svo2.cab.inta-csic.es/theory/newov2/ssap.php?model=bt-settl-cifist&T_eff=2800/4200&logg=5.0/5.0&meta=0.0/0.0&FORMAT=votable",
        timeout=30,
    )
    r.raise_for_status()
    tab = parse_single_table(io.BytesIO(r.content)).to_table()
    # Check unique teffs
    saved = 0
    for row in tab:
        teff = float(row["teff"])
        meta = float(row["meta"]) if "meta" in tab.colnames else 0.0
        logg = float(row["logg"]) if "logg" in tab.colnames else 5.0
        if abs(meta) > 0.05 or abs(logg - 5.0) > 0.1:
            continue
        it = int(round(teff))
        if not ((2700 <= it <= 4200 and it % 100 == 0) or it in (4500, 4800, 5000)):
            continue
        out_csv = f"{out_dir}/btsettl_{int(round(teff))}_g5.0.csv"
        if os.path.exists(out_csv):
            saved += 1
            continue
        url = row["Access.Reference"]
        url_s = url.decode() if isinstance(url, bytes) else str(url)
        rs = requests.get(url_s, timeout=45)
        rs.raise_for_status()
        spec = parse_single_table(io.BytesIO(rs.content)).to_table()
        # Wavelength in Angstrom, flux in erg/cm2/s/A
        lam_col = spec.colnames[0]
        flx_col = spec.colnames[1]
        lam_um = np.asarray(spec[lam_col], dtype=np.float64) / 1e4
        f_lam = np.asarray(spec[flx_col], dtype=np.float64)
        m = (lam_um >= 0.45) & (lam_um <= 5.5) & np.isfinite(f_lam)
        lam_um = lam_um[m]
        f_nu = f_lam[m] * (lam_um ** 2)
        edges = np.geomspace(0.45, 5.5, 450)
        mids = 0.5 * (edges[:-1] + edges[1:])
        f_bin = np.array([
            np.mean(f_nu[(lam_um >= edges[i]) & (lam_um < edges[i + 1])])
            if np.any((lam_um >= edges[i]) & (lam_um < edges[i + 1])) else np.nan
            for i in range(len(mids))
        ])
        keep = np.isfinite(f_bin) & (f_bin > 0)
        # Normalize to 1.0 at ~1.6 um
        norm_idx = int(np.argmin(np.abs(mids[keep] - 1.60)))
        norm_val = float(f_bin[keep][norm_idx])
        pd.DataFrame({"lambda_um": mids[keep], "fnu_rel": f_bin[keep] / norm_val}).to_csv(out_csv, index=False)
        saved += 1
        print(f"  [BT-Settl] saved Teff={int(round(teff))}K ({np.sum(keep)} bins)", flush=True)
    print(f"[BT-Settl] Total models ready: {saved}", flush=True)


def fetch_radio_tapvizier(recs):
    # Batch OR cone queries across all 10 Hephaistos targets
    cats = [
        ("VLASS_QL1", "J/ApJS/255/30/comp", "RAJ2000,DEJ2000,Ftot,e_Ftot,Fpeak,e_Fpeak,CompName"),
        ("RACS_low", "J/PASA/38/58/catalog", "RAJ2000,DEJ2000,Ftot,e_Ftot,Fpk,ID"),
        ("RACS_mid", "J/PASA/41/3/sources", "RAJ2000,DEJ2000,Ftot,e_Ftot,Fpk,Name"),
        ("FIRST", "VIII/92/first14", "RAJ2000,DEJ2000,Fint,Fpeak,Rms,FIRST"),
        ("NVSS", "VIII/65/nvss", "RAJ2000,DEJ2000,S1.4,e_S1.4,NVSS"),
        ("SUMSS", "VIII/81B/sumss212", "RAJ2000,DEJ2000,St,Sp"),
    ]
    rows = []
    for cname, tbl, cols in cats:
        cond = " OR ".join(
            f"1=CONTAINS(POINT('ICRS',RAJ2000,DEJ2000), CIRCLE('ICRS',{r['ra']:.6f},{r['dec']:.6f},0.0042))"
            for r in recs
        )
        sql = f'SELECT {cols} FROM "{tbl}" WHERE {cond}'
        try:
            res = requests.post(
                TAPVIZIER,
                data={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": sql},
                timeout=30,
            )
            if res.status_code == 200 and not res.text.lstrip().startswith("<"):
                df = pd.read_csv(io.StringIO(res.text))
                if len(df) > 0:
                    coords_r = coord.SkyCoord(df["RAJ2000"].values * u.deg, df["DEJ2000"].values * u.deg)
                    coords_t = coord.SkyCoord([r["ra"] for r in recs] * u.deg, [r["dec"] for r in recs] * u.deg)
                    for idx in range(len(df)):
                        seps = coords_t.separation(coords_r[idx]).arcsec
                        j = int(np.argmin(seps))
                        d = df.iloc[idx].to_dict()
                        rows.append({
                            "target_label": recs[j]["label"],
                            "survey": cname,
                            "sep_arcsec": round(float(seps[j]), 2),
                            "ra": float(d["RAJ2000"]),
                            "dec": float(d["DEJ2000"]),
                            "ftot_mJy": d.get("Ftot", d.get("Fint", d.get("S1.4", d.get("St", np.nan)))),
                            "fpeak_mJy": d.get("Fpeak", d.get("Fpk", d.get("Sp", np.nan))),
                            "name": str(d.get("CompName", d.get("ID", d.get("Name", d.get("FIRST", d.get("NVSS", "")))))),
                        })
                print(f"  [Radio {cname}] {len(df)} hits", flush=True)
            else:
                print(f"  [Radio {cname}] err status={res.status_code} {res.text[:100]}", flush=True)
        except Exception as e:
            print(f"  [Radio {cname}] err: {str(e)[:100]}", flush=True)
    if rows:
        out_df = pd.DataFrame(rows).sort_values(["target_label", "sep_arcsec"])
        out_df.to_csv(f"{WORKDIR}/catalogs/hephaistos_radio_vizier.csv", index=False)
        print("\n[Radio Summary]:\n" + out_df.to_string(index=False), flush=True)


def append_bright_neg_controls():
    neg_path = f"{WORKDIR}/negative_controls.csv"
    neg = pd.read_csv(neg_path, dtype={"source_id": np.int64})
    if len(neg) >= 10:
        return
    q_g = """
    SELECT TOP 20 source_id, ref_epoch, ra, dec, pmra, pmdec, parallax, ruwe, phot_g_mean_mag, bp_rp
    FROM gaiadr4.gaia_source
    WHERE 1 = CONTAINS(POINT('ICRS', ra, dec), CIRCLE('ICRS', 78.44, -25.19, 3.0))
      AND phot_g_mean_mag BETWEEN 15.90 AND 16.55
      AND bp_rp BETWEEN 2.20 AND 2.65
      AND parallax BETWEEN 3.5 AND 8.0
      AND ruwe < 1.12
    """
    rg = requests.post(GAIA_TAP, data={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": q_g}, timeout=45)
    df_cand = pd.read_csv(io.StringIO(rg.text), dtype={"source_id": np.int64})
    conds = " OR ".join(
        f"CONTAINS(POINT('ICRS', ra, dec), CIRCLE('ICRS', {r['ra']:.6f}, {r['dec']:.6f}, 0.0025)) = 1"
        for r in df_cand.iloc[:8].to_dict("records")
    )
    qw = f"SELECT designation, ra, dec, w1mpro, w1sigmpro, w2mpro, w2sigmpro, w3mpro, w4mpro, w1snr, w2snr, w3snr, w4snr FROM allwise_p3as_psd WHERE {conds}"
    wdf = pd.read_csv(io.StringIO(requests.post(IRSA_TAP, data={"REQUEST":"doQuery","LANG":"ADQL","FORMAT":"csv","QUERY":qw}, timeout=30).text))
    cw = coord.SkyCoord(wdf["ra"].values * u.deg, wdf["dec"].values * u.deg)
    added = []
    for r in df_cand.iloc[:8].to_dict("records"):
        c0 = coord.SkyCoord(r["ra"] * u.deg, r["dec"] * u.deg)
        m = cw.separation(c0).arcsec < 3.0
        if np.sum(m) != 1:
            continue
        w = wdf[m].iloc[0]
        if pd.notna(w["w1snr"]) and w["w1snr"] > 25 and pd.notna(w["w2snr"]) and w["w2snr"] > 20 and (pd.isna(w["w3snr"]) or w["w3snr"] < 2.0) and (pd.isna(w["w4snr"]) or w["w4snr"] < 2.0):
            qg2 = f"SELECT COUNT(*) FROM gaiadr4.gaia_source WHERE 1=CONTAINS(POINT('ICRS',ra,dec), CIRCLE('ICRS',{r['ra']},{r['dec']},0.0042))"
            cnt = int(requests.post(GAIA_TAP, data={"REQUEST":"doQuery","LANG":"ADQL","FORMAT":"csv","QUERY":qg2}, timeout=30).text.splitlines()[1])
            if cnt == 1 and int(r["source_id"]) not in set(neg["source_id"]):
                r.update({f"wise_{k}": w[k] for k in ["designation","w1mpro","w2mpro","w3mpro","w4mpro","w1snr","w2snr","w3snr","w4snr"]})
                added.append(r)
                print(f"[Bright NegCtrl] DR4={r['source_id']} G={r['phot_g_mean_mag']:.2f} BP-RP={r['bp_rp']:.2f}", flush=True)
                if len(added) >= 2:
                    break
    if added:
        pd.concat([neg, pd.DataFrame(added)], ignore_index=True).to_csv(neg_path, index=False)


def fetch_dr4_vari_and_epochs(recs):
    # Query vari_summary first (single query)
    ids = ",".join(str(int(r["source_id"])) for r in recs)
    qvs = f"SELECT * FROM gaiadr4.vari_summary WHERE source_id IN ({ids})"
    try:
        rvs = requests.post(GAIA_TAP, data={"REQUEST":"doQuery","LANG":"ADQL","FORMAT":"csv","QUERY":qvs}, timeout=60)
        if rvs.status_code == 200 and not rvs.text.lstrip().startswith("<"):
            df_vs = pd.read_csv(io.StringIO(rvs.text), dtype={"source_id": np.int64})
            df_vs.to_csv(f"{WORKDIR}/catalogs/gaiadr4_vari_summary.csv", index=False)
            print(f"[DR4 vari_summary] {len(df_vs)} rows", flush=True)
    except Exception as e:
        print(f"[DR4 vari_summary] err: {str(e)[:100]}", flush=True)

    # Fetch EPOCH_PHOTOMETRY cleanly per target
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
                    timeout=50,
                )
                if r.status_code == 200 and "mag" in r.text:
                    with open(out_csv, "w") as f:
                        f.write(r.text)
            except Exception as e:
                print(f"[DR4 EpochPhot {lbl}] timeout/err: {str(e)[:80]}", flush=True)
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
    fetch_btsettl()
    fetch_radio_tapvizier(recs)
    append_bright_neg_controls()
    fetch_dr4_vari_and_epochs(recs)


if __name__ == "__main__":
    main()
