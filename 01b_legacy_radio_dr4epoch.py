#!/usr/bin/env python3
"""Step 1b: Query DESI Legacy Survey DR10 Tractor + unWISE forced photometry,
VizieR radio & NIR catalogs (VLASS, RACS, FIRST, NVSS, VHS, VMC, CatWISE2020),
and Gaia DR4 DataLink EPOCH_PHOTOMETRY for all 10 Hephaistos targets.
"""
import io
import os
import requests
import numpy as np
import pandas as pd
from astropy.coordinates import SkyCoord
import astropy.units as u

from pathlib import Path

WORKDIR = str(Path(__file__).resolve().parent)
NOIRLAB_TAP = "https://datalab.noirlab.edu/tap/sync"
VIZIER_TAP = "https://tapvizier.cds.unistra.fr/TAPVizieR/tap/sync"
GAIA_DL = "https://gea.esac.esa.int/data-server/data"

os.makedirs(f"{WORKDIR}/catalogs/dr4_epoch_phot", exist_ok=True)
os.makedirs(f"{WORKDIR}/cutouts_legacy", exist_ok=True)


def tap_csv(url, sql, timeout=45):
    r = requests.post(
        url,
        data={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": sql},
        timeout=timeout,
    )
    r.raise_for_status()
    if r.text.lstrip().startswith("<"):
        raise RuntimeError(r.text[:500])
    return pd.read_csv(io.StringIO(r.text))


def main():
    dr4 = pd.read_csv(f"{WORKDIR}/catalogs/hephaistos_gaia_dr4.csv", dtype={"source_id": np.int64})
    recs = dr4.to_dict("records")

    # 1. Legacy Survey DR10 Tractor (q3c_radial_query)
    ls_all = []
    for rec in recs:
        lbl = rec["label"]
        ra, dec = rec["ra"], rec["dec"]
        c0 = SkyCoord(ra=ra * u.deg, dec=dec * u.deg)
        sql = f"""
        SELECT ls_id, release, brickid, objid, type, ra, dec,
               flux_g, flux_r, flux_i, flux_z, flux_w1, flux_w2, flux_w3, flux_w4,
               flux_ivar_g, flux_ivar_r, flux_ivar_i, flux_ivar_z,
               flux_ivar_w1, flux_ivar_w2, flux_ivar_w3, flux_ivar_w4,
               sersic, shape_r, gaia_phot_g_mean_mag, ref_id
        FROM ls_dr10.tractor
        WHERE q3c_radial_query(ra, dec, {ra}, {dec}, 0.005)
        """
        try:
            df = tap_csv(NOIRLAB_TAP, sql)
            if len(df) > 0:
                df["target_label"] = lbl
                df["sep_arcsec"] = SkyCoord(ra=df["ra"].values * u.deg, dec=df["dec"].values * u.deg).separation(c0).arcsec
                ls_all.append(df)
                print(f"[LS DR10] {lbl}: {len(df)} sources within 18\"")
            else:
                print(f"[LS DR10] {lbl}: 0 sources (outside footprint)")
        except Exception as e:
            print(f"[LS DR10] {lbl} err: {str(e)[:120]}")

        # Also download Legacy DR10 RGB JPEG cutout + FITS cutout (if in footprint)
        for ext, url in [
            ("jpg", f"https://www.legacysurvey.org/viewer/jpeg-cutout?ra={ra}&dec={dec}&layer=ls-dr10&pixscale=0.262&size=96"),
            ("fits", f"https://www.legacysurvey.org/viewer/fits-cutout?ra={ra}&dec={dec}&layer=ls-dr10&pixscale=0.262&size=96&bands=grz"),
        ]:
            out_p = f"{WORKDIR}/cutouts_legacy/{lbl}_lsdr10.{ext}"
            if not os.path.exists(out_p):
                try:
                    rc = requests.get(url, timeout=30)
                    if rc.status_code == 200 and len(rc.content) > 500:
                        with open(out_p, "wb") as f:
                            f.write(rc.content)
                except Exception:
                    pass

    if ls_all:
        df_ls = pd.concat(ls_all, ignore_index=True)
        df_ls.to_csv(f"{WORKDIR}/catalogs/hephaistos_legacy_dr10.csv", index=False)

    # 2. VizieR Radio & CatWISE2020 & VHS/VMC checks
    viz_cats = {
        "VLASS_QL1": ("J/ApJS/255/30/comp", "RAJ2000,DEJ2000,Ftot,e_Ftot,Fpeak,e_Fpeak,CompName"),
        "RACS_low": ("J/PASA/38/58/catalog", "RAJ2000,DEJ2000,Ftot,e_Ftot,Fpk,ID"),
        "RACS_mid": ("J/PASA/41/3/sources", "RAJ2000,DEJ2000,Ftot,e_Ftot,Fpk,Name"),
        "FIRST": ("VIII/92/first14", "RAJ2000,DEJ2000,Fint,Fpeak,Rms,FIRST"),
        "NVSS": ("VIII/65/nvss", "RAJ2000,DEJ2000,S1.4,e_S1.4,NVSS"),
        "CatWISE2020": ("II/365/catwise", "Name,RA_ICRS,DE_ICRS,W1mproPM,e_W1mproPM,W2mproPM,e_W2mproPM,pmRA,pmDE"),
    }
    viz_hits = {}
    for cname, (tbl, cols) in viz_cats.items():
        rows = []
        ra_col = "RA_ICRS" if "RA_ICRS" in cols else "RAJ2000"
        dec_col = "DE_ICRS" if "DE_ICRS" in cols else "DEJ2000"
        for rec in recs:
            lbl = rec["label"]
            ra, dec = rec["ra"], rec["dec"]
            c0 = SkyCoord(ra=ra * u.deg, dec=dec * u.deg)
            q = f'SELECT {cols} FROM "{tbl}" WHERE 1=CONTAINS(POINT(\'ICRS\', {ra_col}, {dec_col}), CIRCLE(\'ICRS\', {ra}, {dec}, 0.0042))'
            try:
                df = tap_csv(VIZIER_TAP, q, timeout=30)
                if len(df) > 0:
                    df["target_label"] = lbl
                    df["sep_arcsec"] = SkyCoord(ra=df[ra_col].values * u.deg, dec=df[dec_col].values * u.deg).separation(c0).arcsec
                    rows.append(df)
            except Exception as e:
                pass
        if rows:
            df_v = pd.concat(rows, ignore_index=True)
            df_v.to_csv(f"{WORKDIR}/catalogs/vizier_{cname}.csv", index=False)
            viz_hits[cname] = len(df_v)
            print(f"[VizieR {cname}] {len(df_v)} hits across targets: {sorted(df_v['target_label'].unique())}")
        else:
            print(f"[VizieR {cname}] 0 hits")

    # 3. Gaia DR4 DataLink EPOCH_PHOTOMETRY for all 10
    ep_summary = []
    for rec in recs:
        lbl = rec["label"]
        sid = int(rec["source_id"])
        try:
            r = requests.get(
                GAIA_DL,
                params={"ID": f"Gaia DR4 {sid}", "RETRIEVAL_TYPE": "EPOCH_PHOTOMETRY", "FORMAT": "csv"},
                timeout=30,
            )
            if r.status_code == 200 and "mag" in r.text:
                out_csv = f"{WORKDIR}/catalogs/dr4_epoch_phot/{lbl}_{sid}.csv"
                with open(out_csv, "w") as f:
                    f.write(r.text)
                df_ep = pd.read_csv(io.StringIO(r.text))
                g_ep = df_ep[df_ep["band"] == "G"] if "band" in df_ep.columns else df_ep
                g_clean = g_ep[pd.notna(g_ep["mag"])]
                if "rejected_by_photometry" in g_clean.columns:
                    g_clean = g_clean[~g_clean["rejected_by_photometry"].astype(bool)]
                ep_summary.append({
                    "label": lbl,
                    "source_id": sid,
                    "n_g_epochs": len(g_clean),
                    "g_median": float(np.median(g_clean["mag"])) if len(g_clean) else np.nan,
                    "g_std_mmag": float(np.std(g_clean["mag"]) * 1000.0) if len(g_clean) else np.nan,
                    "g_p95_p05_mmag": float((np.percentile(g_clean["mag"], 95) - np.percentile(g_clean["mag"], 5)) * 1000.0) if len(g_clean) > 5 else np.nan,
                })
        except Exception as e:
            print(f"[DR4 EpochPhot] {lbl}: {str(e)[:100]}")
    if ep_summary:
        df_es = pd.DataFrame(ep_summary)
        df_es.to_csv(f"{WORKDIR}/catalogs/hephaistos_dr4_epoch_phot_summary.csv", index=False)
        print("\nGaia DR4 G-band Epoch Photometry summary:")
        print(df_es.to_string(index=False))


if __name__ == "__main__":
    main()
