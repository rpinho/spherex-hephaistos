#!/usr/bin/env python3
"""Pilot end-to-end validation of SPHEREx extraction on:
  - 1 Negative Control M-dwarf (DR4 2956369617841173376)
  - 1 Positive Control PAH starburst (W0735-5946)
  - 1 Positive Control extreme warm debris disk (Gaia DR3 3004530769758177280)
Verifies absolute flux calibration against 2MASS/WISE, 3.3um PAH detection,
continuum slope recovery, and sub-pixel joint astrometric centroid accuracy.
"""
import io
import os
import sys
from importlib.machinery import SourceFileLoader

import astropy.units as u
import numpy as np
import pandas as pd
import requests
from astropy.coordinates import SkyCoord

from pathlib import Path

WORKDIR = str(Path(__file__).resolve().parent)
eng = SourceFileLoader("eng", f"{WORKDIR}/02_spherex_photometry_engine.py").load_module()

os.makedirs(f"{WORKDIR}/spectra", exist_ok=True)
os.makedirs(f"{WORKDIR}/centroids", exist_ok=True)

GAIA_TAP = "https://gea.esac.esa.int/tap-server/tap/sync"
IRSA_TAP = "https://irsa.ipac.caltech.edu/TAP/sync"


def fetch_dr4_neighbors(ra: float, dec: float) -> pd.DataFrame:
    sql = f"""
    SELECT source_id, ref_epoch, ra, dec, pmra, pmdec, parallax, phot_g_mean_mag, bp_rp
    FROM gaiadr4.gaia_source
    WHERE 1 = CONTAINS(POINT('ICRS', ra, dec), CIRCLE('ICRS', {ra}, {dec}, 0.017))
    """
    r = requests.post(GAIA_TAP, data={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": sql}, timeout=60)
    r.raise_for_status()
    return pd.read_csv(io.StringIO(r.text), dtype={"source_id": np.int64})


def fetch_2mass_wise_fluxes(ra: float, dec: float) -> dict:
    # Vega zero points (Jy): 2MASS J=1594, H=1024, Ks=666.7; WISE W1=309.54, W2=171.787, W3=31.674, W4=8.363
    zp = {"j": 1594.0, "h": 1024.0, "k": 666.7, "w1": 309.540, "w2": 171.787, "w3": 31.674, "w4": 8.363}
    lam = {"j": 1.235, "h": 1.662, "k": 2.159, "w1": 3.3526, "w2": 4.6028, "w3": 11.5608, "w4": 22.0883}
    out = {}
    qt = f"SELECT TOP 1 j_m, j_cmsig, h_m, h_cmsig, k_m, k_cmsig FROM fp_psc WHERE 1=CONTAINS(POINT('ICRS',ra,dec), CIRCLE('ICRS',{ra},{dec},0.0015))"
    rt = requests.post(IRSA_TAP, data={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": qt}, timeout=30)
    dft = pd.read_csv(io.StringIO(rt.text))
    if len(dft) > 0:
        r0 = dft.iloc[0]
        for b in ["j", "h", "k"]:
            m = r0[f"{b}_m"]
            e = r0[f"{b}_cmsig"]
            if np.isfinite(m):
                f_uJy = zp[b] * 1e6 * (10 ** (-0.4 * m))
                fe = f_uJy * 0.92103 * e if np.isfinite(e) else np.nan
                out[b] = (lam[b], f_uJy, fe, m)
    qw = f"SELECT TOP 1 w1mpro, w1sigmpro, w2mpro, w2sigmpro, w3mpro, w3sigmpro, w4mpro, w4sigmpro, w3snr, w4snr FROM allwise_p3as_psd WHERE 1=CONTAINS(POINT('ICRS',ra,dec), CIRCLE('ICRS',{ra},{dec},0.0015))"
    rw = requests.post(IRSA_TAP, data={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": qw}, timeout=30)
    dfw = pd.read_csv(io.StringIO(rw.text))
    if len(dfw) > 0:
        r0 = dfw.iloc[0]
        for b in ["w1", "w2", "w3", "w4"]:
            m = r0[f"{b}mpro"]
            e = r0[f"{b}sigmpro"]
            if np.isfinite(m):
                f_uJy = zp[b] * 1e6 * (10 ** (-0.4 * m))
                fe = f_uJy * 0.92103 * e if np.isfinite(e) else np.nan
                out[b] = (lam[b], f_uJy, fe, m, r0.get(f"{b}snr", np.nan))
    return out


def bin_spectrum(df: pd.DataFrame, n_per_det: int = 17) -> pd.DataFrame:
    """Inverse-variance weighted spectral binning on clean (non-bad_core) points."""
    clean = df[(~df["bad_core"]) & np.isfinite(df["flux_uJy"]) & np.isfinite(df["flux_err_uJy"]) & (df["flux_err_uJy"] > 0)].copy()
    if len(clean) == 0:
        return pd.DataFrame()
    # Nominal 102 SPHEREx channels (~17 bins per detector in log-lambda)
    bins_out = []
    for det in range(1, 7):
        sub = clean[clean["det"] == det]
        if len(sub) == 0:
            continue
        edges = np.linspace(sub["lambda_um"].min() - 1e-4, sub["lambda_um"].max() + 1e-4, n_per_det + 1)
        for i in range(n_per_det):
            b = sub[(sub["lambda_um"] >= edges[i]) & (sub["lambda_um"] < edges[i + 1])]
            if len(b) == 0:
                continue
            # Use statistical errors for inverse-variance weighting, then propagate 3% floor
            w = 1.0 / (b["flux_err_stat_uJy"].values ** 2)
            # 3-sigma iterative clip if >= 4 points
            f_vals = b["flux_uJy"].values
            if len(b) >= 4:
                med = np.median(f_vals)
                mad = 1.4826 * np.median(np.abs(f_vals - med))
                keep = np.abs(f_vals - med) <= max(3.5 * mad, 3.5 * np.median(b["flux_err_uJy"].values))
                if np.sum(keep) >= 2:
                    b = b[keep]
                    f_vals = b["flux_uJy"].values
                    w = 1.0 / (b["flux_err_stat_uJy"].values ** 2)
            f_mean = float(np.sum(w * f_vals) / np.sum(w))
            ferr_stat = float(1.0 / np.sqrt(np.sum(w)))
            ferr_tot = float(np.hypot(ferr_stat, 0.03 * abs(f_mean)))
            bins_out.append({
                "det": det,
                "n_obs": len(b),
                "lambda_um": float(np.average(b["lambda_um"].values, weights=w)),
                "flux_uJy": f_mean,
                "flux_err_uJy": ferr_tot,
                "flux_err_stat_uJy": ferr_stat,
                "ap25_uJy": float(b.ap25_corr_uJy.median()) if b.ap25_corr_uJy.notna().any() else np.nan,
            })
    return pd.DataFrame(bins_out).sort_values("lambda_um").reset_index(drop=True)


def main():
    calibs = eng.CalibrationBank()

    # Fetch exact DR4 info for NegCtrl_1 and PosCtrl_Debris_3004530769758177280
    q = """
    SELECT source_id, ref_epoch, ra, dec, pmra, pmdec, parallax, phot_g_mean_mag, bp_rp, ruwe
    FROM gaiadr4.gaia_source
    WHERE source_id IN (2956369617841173376, 3004530769758177280)
    """
    df_g = pd.read_csv(
        io.StringIO(requests.post(GAIA_TAP, data={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": q}, timeout=30).text),
        dtype={"source_id": np.int64},
    )
    pilot_targets = []
    for r in df_g.to_dict("records"):
        key = "NegCtrl_01" if int(r["source_id"]) == 2956369617841173376 else "PosCtrl_Debris_CH"
        pilot_targets.append((key, r))
    pilot_targets.append((
        "PosCtrl_PAH_W0735",
        {"source_id": -1, "ra": 113.7701419, "dec": -59.7701115, "pmra": 0.0, "pmdec": 0.0, "ref_epoch": 2010.5}
    ))

    for key, info in pilot_targets:
        print("=" * 70)
        print(f"PILOT: {key} (RA={info['ra']:.6f}, Dec={info['dec']:.6f})")
        eng.download_cutouts_for_target(key, info["ra"], info["dec"], size_deg=0.04, max_workers=4, strip_epsf=True)
        neigh = fetch_dr4_neighbors(info["ra"], info["dec"])
        spec_raw = eng.extract_target_spectrum(key, info, neigh, calibs)
        spec_raw.to_csv(f"{WORKDIR}/spectra/{key}_raw.csv", index=False)
        spec_bin = bin_spectrum(spec_raw)
        spec_bin.to_csv(f"{WORKDIR}/spectra/{key}_binned.csv", index=False)

        ext = fetch_2mass_wise_fluxes(info["ra"], info["dec"])
        print("  External J/H/Ks/W1/W2 (uJy) vs SPHEREx binned:")
        for b, vals in ext.items():
            lam0, f_ext = vals[0], vals[1]
            near = spec_bin[np.abs(spec_bin["lambda_um"] - lam0) < 0.25]
            f_spx = float(np.median(near["flux_uJy"])) if len(near) else np.nan
            ratio = f_spx / f_ext if (np.isfinite(f_spx) and f_ext > 0) else np.nan
            print(f"    {b.upper():3s} ({lam0:.2f} um): ext={f_ext:8.1f} uJy | spx={f_spx:8.1f} uJy | ratio={ratio:.3f}")

        # Check 3.3 um PAH region (3.15-3.45 vs continuum 2.8-3.1, 3.5-3.8)
        cont = spec_bin[((spec_bin["lambda_um"] >= 2.75) & (spec_bin["lambda_um"] <= 3.12)) | ((spec_bin["lambda_um"] >= 3.48) & (spec_bin["lambda_um"] <= 3.80))]
        pah = spec_bin[(spec_bin["lambda_um"] >= 3.22) & (spec_bin["lambda_um"] <= 3.38)]
        if len(cont) and len(pah):
            c_med = float(np.median(cont["flux_uJy"]))
            p_max = float(pah["flux_uJy"].max())
            p_mean = float(np.average(pah["flux_uJy"], weights=1.0 / (pah["flux_err_stat_uJy"] ** 2)))
            p_err = float(1.0 / np.sqrt(np.sum(1.0 / (pah["flux_err_stat_uJy"] ** 2))))
            print(f"  3.3um PAH check: cont_med={c_med:.1f} uJy | pah_mean={p_mean:.1f}+-{p_err:.1f} uJy | peak={p_max:.1f} uJy | snr_exc={(p_mean-c_med)/p_err:.1f}")

        # Run joint astrometric centroid test in D1 (0.75-1.1) and D4 (2.4-3.8)
        for blabel, l0, l1 in [("D1_0.75-1.1", 0.75, 1.12), ("D4_2.4-3.8", 2.4, 3.85)]:
            res = eng.joint_astrometric_centroid_band(key, info, neigh, calibs, l0, l1, grid_max_arcsec=4.0, grid_step_arcsec=0.25)
            if res.get("ok"):
                print(f"  Centroid {blabel}: n={res['n_exp']} dRA={res['best_dra_arcsec']:+.2f} dDec={res['best_ddec_arcsec']:+.2f}\" (offset={res['best_offset_arcsec']:.2f}\", 1sig=({res['sig_ra_arcsec']:.2f},{res['sig_dec_arcsec']:.2f})\") | dchi2_zero={res['delta_chi2_zero_vs_best']:.2f} | snr={res['snr_peak']:.1f}")


if __name__ == "__main__":
    main()
