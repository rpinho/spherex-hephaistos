#!/usr/bin/env python3
"""Dipole-Free Two-Component Spatial Test on D4-6 & D5-6:
Simultaneously fits f_star * PSF(pos_D23) + f_comp * PSF(pos_trial) + neighbors + sky
at each trial offset (dRA, dDec) in +-4.5\" from the propagated Gaia position.
The stellar flux floats per exposure; its position is fixed to the measured D23 center.
The positive-component scan is calibrated against negative controls, not a Gaussian z test.
"""
import json
import os
from importlib.machinery import SourceFileLoader

import numpy as np
import pandas as pd

from pathlib import Path

WORKDIR = str(Path(__file__).resolve().parent)
eng = SourceFileLoader("eng", f"{WORKDIR}/02_spherex_photometry_engine.py").load_module()
cm = SourceFileLoader("cm", f"{WORKDIR}/02b_centroid_and_models.py").load_module()
wk = SourceFileLoader("wk", f"{WORKDIR}/04_pipeline_worker.py").load_module()


def test_dipole_free(key: str, patches: list, summary: dict, lam_min=2.42, lam_max=5.02):
    sub = [p for p in patches if lam_min <= p["lambda_um"] <= lam_max]
    if len(sub) < 6:
        return {}
    cos_dec = np.cos(np.deg2rad(sub[0]["t_dec"]))
    # Star fixed at D23 measured centroid (sub-10 mas optical/NIR center in SPHEREx frame)
    dra_star = float(summary.get("cent_D23_best_dra_arcsec", 0.0))
    ddec_star = float(summary.get("cent_D23_best_ddec_arcsec", 0.0))

    # Build projected residuals after projecting out [PSF_star(@D23), neighbors, sky].
    proj = []
    null_chi2 = 0.0
    for p in sub:
        ra_s = p["t_ra"] + (dra_star / 3600.0) / cos_dec
        dec_s = p["t_dec"] + (ddec_star / 3600.0)
        sx, sy = p["wcs"].world_to_pixel_values(ra_s, dec_s)
        st_s, xll_s, yll_s = eng.render_epsf_stamp_centered(p["epsf"], float(sx) - p["x0"], float(sy) - p["y0"], stamp_size=11, unit_flux=True)
        star_col = eng._place_stamp_in_window(st_s, xll_s, yll_s, p["wh"], p["ww"]).ravel()

        B_cols = [star_col] + p["neigh_cols"] + [np.ones(p["wh"] * p["ww"], dtype=np.float64)]
        B = np.column_stack(B_cols)
        d = np.where(p["bad_w"], 0.0, p["sub_img_raw"]).ravel()
        w = p["w"]
        Bw = B * w[:, None]
        BTWB_inv = np.linalg.pinv(B.T @ Bw, rcond=1e-6)
        d_perp = d - B @ (BTWB_inv @ (Bw.T @ d))
        null_chi2 += float(np.sum(w * d_perp * d_perp))
        proj.append((p, B, Bw, BTWB_inv, d_perp))

    dra_c = np.arange(-4.5, 4.501, 0.45)
    ddec_c = np.arange(-4.5, 4.501, 0.45)
    chi2_c, flux_c, ferr_c = cm._eval_shift_grid(proj, dra_c, ddec_c, cos_dec, null_chi2, positive_only=True)
    # Exclude inner r < 0.6\" where component is completely collinear with Star(@D23)
    XX, YY = np.meshgrid(dra_c, ddec_c)
    rr = np.hypot(XX - dra_star, YY - ddec_star)
    chi2_masked = np.where(rr >= 0.7, chi2_c, np.inf)
    iy0, ix0 = np.unravel_index(np.argmin(chi2_masked), chi2_masked.shape)
    dchi2 = max(0.0, float(null_chi2 - chi2_masked[iy0, ix0]))
    f_comp = float(flux_c[iy0, ix0])
    fe_comp = float(ferr_c[iy0, ix0])
    return {
        "key": key,
        "boundary": bool(ix0 in (0,len(dra_c)-1) or iy0 in (0,len(ddec_c)-1)),
        "n_trials": int(np.isfinite(chi2_masked).sum()),
        "dRA_d23": dra_star, "dDec_d23": ddec_star,
        "band": f"{lam_min:.1f}-{lam_max:.1f}",
        "dRA_comp": round(float(dra_c[ix0]), 2),
        "dDec_comp": round(float(ddec_c[iy0]), 2),
        "sep_comp": round(float(np.hypot(dra_c[ix0] - dra_star, ddec_c[iy0] - ddec_star)), 2),
        "dchi2_comp": round(dchi2, 2),
        "sig_comp": round(float(np.sqrt(dchi2)), 1),
        "f_comp_uJy": round(f_comp, 1),
        "ferr_uJy": round(fe_comp, 1),
    }


def main():
    calibs = eng.CalibrationBank()
    cat = wk.get_target_catalog()
    nc = pd.read_csv(f"{WORKDIR}/catalogs/gaia_dr4_neighbors_60arcsec.csv", dtype={"source_id": np.int64})
    keys = [key for key in cat if cat[key]['kind'] != 'pos_pah']
    rows = []
    for k in keys:
        sp = f"{WORKDIR}/centroids/{k}_summary.json"
        if not os.path.exists(sp):
            raise FileNotFoundError(sp)
        summ = json.load(open(sp))
        neigh = wk.get_dr4_neighbors(cat[k]["ra"], cat[k]["dec"], cache_df=nc)
        patches = cm.preload_target_patches(k, cat[k], neigh, calibs, win_half=10)
        res = test_dipole_free(k, patches, summ, 2.42, 5.02)
        rows.append(res)
        print(res, flush=True)
    df = pd.DataFrame(rows)
    df.to_csv(f"{WORKDIR}/centroids/dipole_free_d46_test.csv", index=False)


if __name__ == "__main__":
    main()
