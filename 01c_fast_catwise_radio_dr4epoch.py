#!/usr/bin/env python3
"""Step 1c (Fast): CatWISE2020 (IRSA TAP), Radio Surveys (astroquery.vizier),
Missing Legacy/DES Cutout for B, Gaia DR4 Epoch Photometry + Lomb-Scargle,
and appending 2 brighter G~16 negative controls.
"""
import io
import os
import astropy.coordinates as coord
import astropy.units as u
import numpy as np
import pandas as pd
import requests
from astropy.timeseries import LombScargle
from astroquery.vizier import Vizier

from pathlib import Path

WORKDIR = str(Path(__file__).resolve().parent)
IRSA_TAP = "https://irsa.ipac.caltech.edu/TAP/sync"
GAIA_TAP = "https://gea.esac.esa.int/tap-server/tap/sync"
GAIA_DL = "https://gea.esac.esa.int/data-server/data"

os.makedirs(f"{WORKDIR}/catalogs/dr4_epoch_phot", exist_ok=True)
os.makedirs(f"{WORKDIR}/cutouts_legacy", exist_ok=True)


def query_irsa(sql, timeout=30):
    r = requests.post(
        IRSA_TAP,
        data={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": sql},
        timeout=timeout,
    )
    r.raise_for_status()
    return pd.read_csv(io.StringIO(r.text))


def main():
    dr4 = pd.read_csv(f"{WORKDIR}/catalogs/hephaistos_gaia_dr4.csv", dtype={"source_id": np.int64})
    recs = dr4.to_dict("records")

    # 1. CatWISE2020 from IRSA TAP (skip if already saved)
    cat_csv = f"{WORKDIR}/catalogs/hephaistos_catwise2020.csv"
    if not os.path.exists(cat_csv):
        cat_rows = []
        for rec in recs:
            lbl = rec["label"]
            ra, dec = rec["ra"], rec["dec"]
            c0 = coord.SkyCoord(ra=ra * u.deg, dec=dec * u.deg)
            sql = f"""
            SELECT source_name, source_id, ra, dec, pmra, pmdec, sigpmra, sigpmdec,
                   w1mpro, w1sigmpro, w2mpro, w2sigmpro, w1snr, w2snr, w1mpro_pm, w2mpro_pm
            FROM catwise_2020
            WHERE CONTAINS(POINT('ICRS', ra, dec), CIRCLE('ICRS', {ra}, {dec}, 0.0042)) = 1
            """
            try:
                df = query_irsa(sql, timeout=25)
                if len(df) > 0:
                    df["target_label"] = lbl
                    df["sep_arcsec"] = coord.SkyCoord(df["ra"].values * u.deg, df["dec"].values * u.deg).separation(c0).arcsec
                    cat_rows.append(df)
            except Exception as e:
                print(f"[CatWISE] {lbl} err: {e}")
        if cat_rows:
            df_cat = pd.concat(cat_rows, ignore_index=True).sort_values(["target_label", "sep_arcsec"])
            df_cat.to_csv(cat_csv, index=False)

    # 2. Fast VizieR cone searches for Radio catalogs (astroquery.vizier)
    v = Vizier(columns=["*"], row_limit=50)
    radio_cats = {
        "VLASS_QL1": "J/ApJS/255/30/comp",
        "VLASS_QL2": "J/ApJS/271/17/comp",
        "RACS_low": "J/PASA/38/58/catalog",
        "RACS_mid": "J/PASA/41/3/sources",
        "FIRST": "VIII/92/first14",
        "NVSS": "VIII/65/nvss",
    }
    rad_rows = []
    # Check VLASS & RACS & FIRST & NVSS cleanly
    for rname, vcat in radio_cats.items():
        for rec in recs:
            lbl = rec["label"]
            c0 = coord.SkyCoord(ra=rec["ra"] * u.deg, dec=rec["dec"] * u.deg)
            try:
                res = v.query_region(c0, radius=15 * u.arcsec, catalog=vcat)
                if len(res) > 0:
                    df = res[0].to_pandas()
                    ra_c = [c for c in df.columns if c.upper() in ("RAJ2000", "RA_ICRS", "RA")][0]
                    de_c = [c for c in df.columns if c.upper() in ("DEJ2000", "DE_ICRS", "DEC")][0]
                    seps = coord.SkyCoord(df[ra_c].values * u.deg, df[de_c].values * u.deg).separation(c0).arcsec
                    for idx in range(len(df)):
                        row = df.iloc[idx].to_dict()
                        rad_rows.append({
                            "target_label": lbl,
                            "survey": rname,
                            "sep_arcsec": float(seps[idx]),
                            "ra": float(row[ra_c]),
                            "dec": float(row[de_c]),
                            "ftot_mJy": row.get("Ftot", row.get("Fint", row.get("S1.4", np.nan))),
                            "fpeak_mJy": row.get("Fpeak", row.get("Fpk", np.nan)),
                            "name": str(row.get("CompName", row.get("ID", row.get("Name", row.get("FIRST", row.get("NVSS", "")))))),
                        })
            except Exception as e:
                print(f"[Radio {rname} {lbl}] err: {str(e)[:80]}")
                break
    if rad_rows:
        df_rad = pd.DataFrame(rad_rows).sort_values(["target_label", "sep_arcsec"])
        df_rad.to_csv(f"{WORKDIR}/catalogs/hephaistos_radio_vizier.csv", index=False)
        print(f"\n[Radio] Saved {len(df_rad)} matches:")
        print(df_rad.to_string(index=False))

    # 3. Missing cutout for B (safe try/except; legacysurvey-south mirror)
    b_rec = [r for r in recs if r["label"] == "B"][0]
    for layer in ["ls-dr10", "des-dr2"]:
        for ext, ep in [("jpg", "jpeg-cutout"), ("fits", "fits-cutout")]:
            out_p = f"{WORKDIR}/cutouts_legacy/B_{layer}.{ext}"
            if not os.path.exists(out_p):
                url = f"https://www.legacysurvey.org/viewer/{ep}?ra={b_rec['ra']}&dec={b_rec['dec']}&layer={layer}&pixscale=0.262&size=96"
                if ext == "fits":
                    url += "&bands=grz"
                try:
                    rc = requests.get(url, timeout=20)
                    if rc.status_code == 200 and len(rc.content) > 500:
                        with open(out_p, "wb") as f:
                            f.write(rc.content)
                        print(f"[Viewer B] saved {os.path.basename(out_p)} ({len(rc.content)} bytes)")
                except Exception as e:
                    print(f"[Viewer B] {layer}.{ext} skipped ({str(e)[:80]})")

    # 4. Gaia DR4 DataLink EPOCH_PHOTOMETRY + Lomb-Scargle + vari_summary
    ep_summary = []
    for rec in recs:
        lbl = rec["label"]
        sid = int(rec["source_id"])
        out_csv = f"{WORKDIR}/catalogs/dr4_epoch_phot/{lbl}_{sid}.csv"
        if not os.path.exists(out_csv):
            r = requests.get(
                GAIA_DL,
                params={"ID": f"Gaia DR4 {sid}", "RETRIEVAL_TYPE": "EPOCH_PHOTOMETRY", "FORMAT": "csv"},
                timeout=30,
            )
            if r.status_code == 200 and "mag" in r.text:
                with open(out_csv, "w") as f:
                    f.write(r.text)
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
                    "label": lbl,
                    "source_id": sid,
                    "n_g": len(g_clean),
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
        print("\n[DR4 Epoch Photometry + Lomb-Scargle]:")
        print(df_es.to_string(index=False))

    # 5. Append 2 brighter G~16.0-16.5 negative controls in ONE batch IRSA query
    neg_path = f"{WORKDIR}/negative_controls.csv"
    neg = pd.read_csv(neg_path, dtype={"source_id": np.int64})
    if len(neg) < 10:
        # Take the brightest 2956386660271411968 and add 2 more via Gaia+AllWISE batch match
        q_g = """
        SELECT TOP 20 source_id, ref_epoch, ra, dec, pmra, pmdec, parallax, ruwe, phot_g_mean_mag, bp_rp
        FROM gaiadr4.gaia_source
        WHERE 1 = CONTAINS(POINT('ICRS', ra, dec), CIRCLE('ICRS', 78.44, -25.19, 3.0))
          AND phot_g_mean_mag BETWEEN 15.90 AND 16.55
          AND bp_rp BETWEEN 2.20 AND 2.65
          AND parallax BETWEEN 3.5 AND 8.0
          AND ruwe < 1.12
        """
        rg = requests.post(GAIA_TAP, data={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": q_g}, timeout=30)
        df_cand = pd.read_csv(io.StringIO(rg.text), dtype={"source_id": np.int64})
        added = []
        # Query AllWISE in single 3 deg box at IRSA (loop first 8 using OR predicates)
        conds = " OR ".join(
            f"CONTAINS(POINT('ICRS', ra, dec), CIRCLE('ICRS', {r['ra']:.6f}, {r['dec']:.6f}, 0.0025)) = 1"
            for r in df_cand.iloc[:8].to_dict("records")
        )
        qw = f"SELECT designation, ra, dec, w1mpro, w1sigmpro, w2mpro, w2sigmpro, w3mpro, w4mpro, w1snr, w2snr, w3snr, w4snr FROM allwise_p3as_psd WHERE {conds}"
        wdf = query_irsa(qw, timeout=30)
        cw = coord.SkyCoord(wdf["ra"].values * u.deg, wdf["dec"].values * u.deg)
        for r in df_cand.iloc[:8].to_dict("records"):
            c0 = coord.SkyCoord(r["ra"] * u.deg, r["dec"] * u.deg)
            m = cw.separation(c0).arcsec < 3.0
            if np.sum(m) != 1:
                continue
            w = wdf[m].iloc[0]
            if pd.notna(w["w1snr"]) and w["w1snr"] > 25 and pd.notna(w["w2snr"]) and w["w2snr"] > 20 and (pd.isna(w["w3snr"]) or w["w3snr"] < 2.0) and (pd.isna(w["w4snr"]) or w["w4snr"] < 2.0):
                # verify isolated in Gaia
                qg2 = f"SELECT COUNT(*) FROM gaiadr4.gaia_source WHERE 1=CONTAINS(POINT('ICRS',ra,dec), CIRCLE('ICRS',{r['ra']},{r['dec']},0.0042))"
                cnt = int(requests.post(GAIA_TAP, data={"REQUEST":"doQuery","LANG":"ADQL","FORMAT":"csv","QUERY":qg2}, timeout=15).text.splitlines()[1])
                if cnt == 1 and int(r["source_id"]) not in set(neg["source_id"]):
                    r.update({f"wise_{k}": w[k] for k in ["designation","w1mpro","w2mpro","w3mpro","w4mpro","w1snr","w2snr","w3snr","w4snr"]})
                    added.append(r)
                    print(f"[Bright NegCtrl] DR4={r['source_id']} G={r['phot_g_mean_mag']:.2f} BP-RP={r['bp_rp']:.2f} W3snr={w['w3snr']}")
                    if len(added) >= 2:
                        break
        if added:
            pd.concat([neg, pd.DataFrame(added)], ignore_index=True).to_csv(neg_path, index=False)


if __name__ == "__main__":
    main()
