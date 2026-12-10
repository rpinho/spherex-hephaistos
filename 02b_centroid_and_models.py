#!/usr/bin/env python3
"""Fast in-memory SPHEREx extraction + Two-Stage Sub-Pixel Joint Astrometric
Centroiding + Companion-Deblended Extraction + BT-Settl/Empirical Photosphere
& PAH/Continuum Spectral Diagnosis.
"""
import glob
import os
import warnings
from importlib.machinery import SourceFileLoader
from typing import Callable, Dict, List, Optional, Tuple

import astropy.coordinates as coord
import astropy.units as u
import numpy as np
import pandas as pd
from astropy.io import fits
from astropy.time import Time
from astropy.wcs import WCS, FITSFixedWarning
from erfa import ErfaWarning
from photutils.psf import ImagePSF

warnings.filterwarnings("ignore", category=FITSFixedWarning)
warnings.filterwarnings("ignore", category=ErfaWarning)

from pathlib import Path

WORKDIR = str(Path(__file__).resolve().parent)
eng = SourceFileLoader("eng", f"{WORKDIR}/02_spherex_photometry_engine.py").load_module()


def preload_target_patches(
    target_key: str,
    target_info: dict,
    neighbors_df: Optional[pd.DataFrame],
    calibs: eng.CalibrationBank,
    win_half: int = 8,
) -> List[dict]:
    """Open each SPHEREx cutout ONCE and cache cropped patches, WCS, ePSF, and propagated Gaia positions."""
    tdir = f"{WORKDIR}/cutouts/{target_key}"
    manifest = pd.read_csv(f"{tdir}/manifest.csv")

    t_ra_ref = float(target_info["ra"])
    t_dec_ref = float(target_info["dec"])
    t_pmra = float(target_info.get("pmra", 0.0))
    t_pmdec = float(target_info.get("pmdec", 0.0))
    t_epoch = float(target_info.get("ref_epoch", 2017.5))

    if neighbors_df is not None and len(neighbors_df) > 0:
        sid = target_info.get("source_id", None)
        if sid is not None and "source_id" in neighbors_df.columns and int(sid) > 0:
            neighbors_df = neighbors_df[neighbors_df["source_id"] != sid].copy()
        else:
            c_ref = coord.SkyCoord(ra=t_ra_ref * u.deg, dec=t_dec_ref * u.deg)
            seps = coord.SkyCoord(
                ra=neighbors_df["ra"].values * u.deg,
                dec=neighbors_df["dec"].values * u.deg,
            ).separation(c_ref).arcsec
            neighbors_df = neighbors_df[seps > 0.5].copy()

    patches = []
    for mrow in manifest.to_dict("records"):
        fpath = Path(tdir) / mrow["filename"]
        if not os.path.exists(fpath):
            continue
        rel = str(mrow["release"])
        det = int(mrow["det"])
        try:
            with fits.open(fpath, memmap=False) as hdul:
                hdr = hdul["IMAGE"].header
                if hdr.get("FINAST", 0) != 0:
                    continue
                img = hdul["IMAGE"].data.astype(np.float64)
                flags = hdul["FLAGS"].data.astype(np.int64)
                var = hdul["VARIANCE"].data.astype(np.float64)
                zodi = hdul["ZODI"].data.astype(np.float64)
                wcs = WCS(hdr)
        except Exception:
            continue

        ny, nx = img.shape
        mjd_beg = float(hdr.get("MJD-BEG", mrow["time_bounds_lower"]))
        mjd_end = float(hdr.get("MJD-END", mrow["time_bounds_upper"]))
        mjd_mid = 0.5 * (mjd_beg + mjd_end)

        t_ra, t_dec, neigh_coords = eng.propagate_catalog(
            t_ra_ref, t_dec_ref, t_pmra, t_pmdec, t_epoch, neighbors_df, mjd_mid
        )
        tx, ty = wcs.world_to_pixel_values(t_ra, t_dec)
        tx, ty = float(tx), float(ty)
        if not (2.0 < tx < nx - 3.0 and 2.0 < ty < ny - 3.0):
            continue

        x_orig = 1.0 + tx - float(hdr["CRPIX1A"])
        y_orig = 1.0 + ty - float(hdr["CRPIX2A"])
        ix_orig = int(np.clip(np.round(x_orig), 0, 2039))
        iy_orig = int(np.clip(np.round(y_orig), 0, 2039))

        lam_um = float(calibs.cwave[(rel, det)][iy_orig, ix_orig])
        dlam_um = float(calibs.cband[(rel, det)][iy_orig, ix_orig])
        omega_arcsec2 = float(calibs.sapm[(rel, det)][iy_orig, ix_orig])
        epsf_model = calibs.get_epsf_model(rel, det, x_orig, y_orig)
        conv = eng.ARCSEC2_TO_UFLUX_PER_MJYSR * omega_arcsec2

        cx, cy = int(np.round(tx)), int(np.round(ty))
        x0, x1 = max(0, cx - win_half), min(nx, cx + win_half + 1)
        y0, y1 = max(0, cy - win_half), min(ny, cy + win_half + 1)
        wh, ww = y1 - y0, x1 - x0
        if wh < 7 or ww < 7:
            continue

        sub_img = (img - zodi)[y0:y1, x0:x1].copy()
        sub_var = var[y0:y1, x0:x1].copy()
        sub_flg = flags[y0:y1, x0:x1].copy()

        yy_w, xx_w = np.mgrid[0:wh, 0:ww]
        core_mask = ((xx_w - (tx - x0)) ** 2 + (yy_w - (ty - y0)) ** 2) <= (2.5**2)
        if np.any((sub_flg[core_mask] & eng.BAD_PIXEL_FLAGS) != 0):
            continue
        ignore = (sub_flg & eng.IGNORE_PIXEL_FLAGS) != 0
        bad_w = ignore | (~np.isfinite(sub_img)) | (~np.isfinite(sub_var)) | (sub_var <= 0)
        if np.mean(bad_w[core_mask]) > 0.35:
            continue
        w = np.where(bad_w, 0.0, 1.0 / np.where(sub_var > 0, sub_var, 1.0))

        # Precompute neighbor PSF basis columns in window
        neigh_cols = []
        for n_ra, n_dec in neigh_coords:
            nxp, nyp = wcs.world_to_pixel_values(n_ra, n_dec)
            nxp, nyp = float(nxp), float(nyp)
            if (-2.0 <= nxp - x0 <= ww + 1.0) and (-2.0 <= nyp - y0 <= wh + 1.0):
                p_n, xll_n, yll_n = eng.render_epsf_stamp_centered(
                    epsf_model, nxp - x0, nyp - y0, stamp_size=11, unit_flux=True
                )
                placed = eng._place_stamp_in_window(p_n, xll_n, yll_n, wh, ww)
                if np.sum(placed * (w > 0)) > 0.05:
                    neigh_cols.append(placed.ravel())

        patches.append(
            {
                "filename": os.path.basename(fpath),
                "release": rel,
                "det": det,
                "mjd": mjd_mid,
                "lambda_um": lam_um,
                "dlambda_um": dlam_um,
                "t_ra": t_ra,
                "t_dec": t_dec,
                "tx": tx,
                "ty": ty,
                "wcs": wcs,
                "x0": x0,
                "y0": y0,
                "wh": wh,
                "ww": ww,
                "sub_img_raw": sub_img,
                "bad_w": bad_w,
                "w": w.ravel(),
                "conv": conv,
                "epsf": epsf_model,
                "neigh_cols": neigh_cols,
            }
        )
    return patches


def _eval_shift_grid(
    patch_proj: list,
    dra_vals: np.ndarray,
    ddec_vals: np.ndarray,
    cos_dec: float,
    null_chi2: float,
    positive_only: bool = False,
) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    dra, ddec = np.meshgrid(dra_vals, ddec_vals)
    num = np.zeros(dra.size)
    den = np.zeros_like(num)
    raw = np.zeros_like(num)
    dy, dx = np.indices((11, 11)).reshape(2, 1, 121)
    for patch, basis, weighted, inverse, residual in patch_proj:
        px, py = patch['wcs'].world_to_pixel_values(patch['t_ra'] + dra.ravel()/3600/cos_dec,
                                                    patch['t_dec'] + ddec.ravel()/3600)
        px, py = px[:, None] - patch['x0'], py[:, None] - patch['y0']
        xx, yy = np.floor(px-5).astype(int)+dx, np.floor(py-5).astype(int)+dy
        stamps = patch['epsf'].evaluate(xx, yy, 1., px, py)
        stamps /= np.where(stamps.sum(axis=1, keepdims=True)>0, stamps.sum(axis=1, keepdims=True), 1.) * patch['conv']
        stamps *= (xx>=0) & (xx<patch['ww']) & (yy>=0) & (yy<patch['wh'])
        idx = (yy*patch['ww'] + xx).clip(0, residual.size-1)
        weighted_stamps = stamps * patch['w'][idx]
        power = np.einsum('ij,ij->i', weighted_stamps, stamps)
        projections = np.stack([np.einsum('ij,ij->i', weighted_stamps, col[idx]) for col in basis.T], axis=1)
        num += np.einsum('ij,ij->i', weighted_stamps, residual[idx])
        raw += power
        den += power - np.einsum('ij,ij->i', projections @ inverse, projections)
    valid = (den > 1e-30) & (den > .05*raw)
    denom = np.where(valid, den, 1.)
    fitted = np.maximum(0, num) if positive_only else num
    return tuple(values.reshape(dra.shape) for values in (null_chi2 - np.where(valid, fitted**2/denom, 0.),
                 np.where(valid, num/denom, 0.), np.where(valid, 1/np.sqrt(denom), 0.)))


def _scalar_reference_grid(patch_proj, dra_vals, ddec_vals, cos_dec, null_chi2, positive_only=False):
    chi2_map = np.zeros((len(ddec_vals), len(dra_vals)), dtype=np.float64)
    flux_map = np.zeros_like(chi2_map)
    ferr_map = np.zeros_like(chi2_map)
    for iy, ddec in enumerate(ddec_vals):
        for ix, dra in enumerate(dra_vals):
            num = 0.0
            den = 0.0
            den_raw = 0.0
            for p, B, Bw, BTWB_inv, d_perp in patch_proj:
                ra_q = p["t_ra"] + (dra / 3600.0) / cos_dec
                dec_q = p["t_dec"] + (ddec / 3600.0)
                qx, qy = p["wcs"].world_to_pixel_values(ra_q, dec_q)
                stamp, xll, yll = eng.render_epsf_stamp_centered(
                    p["epsf"], float(qx) - p["x0"], float(qy) - p["y0"], stamp_size=11, unit_flux=True
                )
                t_vec = eng._place_stamp_in_window(stamp, xll, yll, p["wh"], p["ww"]).ravel() / p["conv"]
                t_perp = t_vec - B @ (BTWB_inv @ (Bw.T @ t_vec))
                w = p["w"]
                num += float(np.sum(w * t_perp * d_perp))
                den += float(np.sum(w * t_perp * t_perp))
                den_raw += float(np.sum(w * t_vec * t_vec))
            # Reject trial positions completely collinear with a projected-out neighbor star or sky
            if den > 1e-30 and den > 0.05 * den_raw:
                f_hat = num / den
                num_eff = max(0.0, num) if positive_only else num
                chi2_map[iy, ix] = null_chi2 - (num_eff * num_eff) / den
                flux_map[iy, ix] = f_hat
                ferr_map[iy, ix] = 1.0 / np.sqrt(den)
            else:
                chi2_map[iy, ix] = null_chi2
    return chi2_map, flux_map, ferr_map


def fast_joint_centroid_band(
    patches: List[dict],
    lam_min: float,
    lam_max: float,
    subtract_flux_uJy_fn: Optional[Callable[[float], float]] = None,
    coarse_max_arcsec: float = 5.0,
    coarse_step_arcsec: float = 0.5,
    fine_half_arcsec: float = 0.5,
    fine_step_arcsec: float = 0.04,
) -> dict:
    """Two-stage joint sub-pixel centroiding across dithered exposures in [lam_min, lam_max].
    Uses 2D quadratic interpolation around the fine minimum for sub-grid centroiding
    and local Hessian covariance (2 * H^-1) for statistical 1-sigma positional uncertainties.
    """
    sub_patches = [p for p in patches if lam_min <= p["lambda_um"] <= lam_max]
    if len(sub_patches) < 6:
        return {"ok": False, "n_exp": len(sub_patches)}

    cos_dec = np.cos(np.deg2rad(sub_patches[0]["t_dec"]))
    null_chi2 = 0.0
    patch_proj = []

    for p in sub_patches:
        sub_img = p["sub_img_raw"]
        if subtract_flux_uJy_fn is not None:
            f_star_mjysr = float(subtract_flux_uJy_fn(p["lambda_um"])) / p["conv"]
            p_star, xll_s, yll_s = eng.render_epsf_stamp_centered(
                p["epsf"], p["tx"] - p["x0"], p["ty"] - p["y0"], stamp_size=11, unit_flux=True
            )
            sub_img = sub_img - f_star_mjysr * eng._place_stamp_in_window(p_star, xll_s, yll_s, p["wh"], p["ww"])

        d = np.where(p["bad_w"], 0.0, sub_img).ravel()
        B_cols = p["neigh_cols"] + [np.ones(p["wh"] * p["ww"], dtype=np.float64)]
        B = np.column_stack(B_cols)
        w = p["w"]
        Bw = B * w[:, None]
        BTWB = B.T @ Bw
        BTWB_inv = np.linalg.pinv(BTWB, rcond=1e-6)
        d_perp = d - B @ (BTWB_inv @ (Bw.T @ d))
        null_chi2 += float(np.sum(w * d_perp * d_perp))
        patch_proj.append((p, B, Bw, BTWB_inv, d_perp))

    pos_only = subtract_flux_uJy_fn is not None

    # Stage 1: Coarse scan
    dra_c = np.arange(-coarse_max_arcsec, coarse_max_arcsec + 1e-9, coarse_step_arcsec)
    ddec_c = np.arange(-coarse_max_arcsec, coarse_max_arcsec + 1e-9, coarse_step_arcsec)
    chi2_c, flux_c, ferr_c = _eval_shift_grid(patch_proj, dra_c, ddec_c, cos_dec, null_chi2, positive_only=pos_only)
    iy0, ix0 = np.unravel_index(np.argmin(chi2_c), chi2_c.shape)
    dra0, ddec0 = float(dra_c[ix0]), float(ddec_c[iy0])
    # Exact chi2 at (0,0)
    iyz = int(np.argmin(np.abs(ddec_c)))
    ixz = int(np.argmin(np.abs(dra_c)))
    chi2_zero = float(chi2_c[iyz, ixz])
    flux_zero = float(flux_c[iyz, ixz])
    ferr_zero = float(ferr_c[iyz, ixz])

    # Stage 2: Fine scan around Stage 1 minimum
    dra_f = np.arange(dra0 - fine_half_arcsec, dra0 + fine_half_arcsec + 1e-9, fine_step_arcsec)
    ddec_f = np.arange(ddec0 - fine_half_arcsec, ddec0 + fine_half_arcsec + 1e-9, fine_step_arcsec)
    chi2_f, flux_f, ferr_f = _eval_shift_grid(patch_proj, dra_f, ddec_f, cos_dec, null_chi2, positive_only=pos_only)
    iyf, ixf = np.unravel_index(np.argmin(chi2_f), chi2_f.shape)
    best_chi2 = float(chi2_f[iyf, ixf])
    best_dra = float(dra_f[ixf])
    best_ddec = float(ddec_f[iyf])
    best_flux = float(flux_f[iyf, ixf])
    best_ferr = float(ferr_f[iyf, ixf])

    # Sub-grid 2D quadratic fit on 3x3 (or 5x5) window around minimum for continuous centroid and local quadratic Hessian uncertainties
    sig_ra = np.nan
    sig_dec = np.nan
    if 1 <= ixf < len(dra_f) - 1 and 1 <= iyf < len(ddec_f) - 1:
        rx = slice(max(0, ixf - 2), min(len(dra_f), ixf + 3))
        ry = slice(max(0, iyf - 2), min(len(ddec_f), iyf + 3))
        X, Y = np.meshgrid(dra_f[rx] - best_dra, ddec_f[ry] - best_ddec)
        Z = chi2_f[ry, rx] - best_chi2
        M = np.column_stack([np.ones(X.size), X.ravel(), Y.ravel(), X.ravel()**2, X.ravel()*Y.ravel(), Y.ravel()**2])
        coef, *_ = np.linalg.lstsq(M, Z.ravel(), rcond=None)
        c0, bx, by, axx, axy, ayy = coef
        H = np.array([[2 * axx, axy], [axy, 2 * ayy]])
        try:
            eig = np.linalg.eigvalsh(H)
            if np.all(eig > 0):
                # Covariance at Delta chi2 = 1 is 2 * H^-1 because chi2 ~ c0 + 0.5 * dx^T H dx.
                cov_pos = 2.0 * np.linalg.inv(H)
                dx_sub = -np.linalg.solve(H, np.array([bx, by]))
                if np.hypot(dx_sub[0], dx_sub[1]) < 2.0 * fine_step_arcsec:
                    best_dra += float(dx_sub[0])
                    best_ddec += float(dx_sub[1])
                sig_ra = float(np.sqrt(cov_pos[0, 0]))
                sig_dec = float(np.sqrt(cov_pos[1, 1]))
        except Exception:
            pass

    boundary = ixf in (0, len(dra_f)-1) or iyf in (0, len(ddec_f)-1)

    # 1-sigma radial position uncertainty & offset significance
    offset = float(np.hypot(best_dra, best_ddec))
    sig_rad = float(np.hypot(sig_ra, sig_dec) / np.sqrt(2.0)) if (np.isfinite(sig_ra) and np.isfinite(sig_dec)) else np.nan
    dchi2_zero_vs_best = max(0.0, float(chi2_zero - best_chi2))

    return {
        "ok": True,
        "boundary": boundary,
        "n_exp": len(sub_patches),
        "best_dra_arcsec": best_dra,
        "best_ddec_arcsec": best_ddec,
        "best_offset_arcsec": offset,
        "sig_ra_arcsec": sig_ra,
        "sig_dec_arcsec": sig_dec,
        "sig_rad_arcsec": sig_rad,
        "offset_snr_chi2": float(np.sqrt(dchi2_zero_vs_best)),
        "best_flux_uJy": best_flux,
        "best_ferr_uJy": best_ferr,
        "snr_peak": float(best_flux / best_ferr) if best_ferr > 0 else np.nan,
        "flux_at_zero_uJy": flux_zero,
        "ferr_at_zero_uJy": ferr_zero,
        "delta_chi2_zero_vs_best": dchi2_zero_vs_best,
        "delta_chi2_best_vs_null": max(0.0, float(null_chi2 - best_chi2)),
        "coarse_dra": dra_c,
        "coarse_ddec": ddec_c,
        "coarse_chi2": chi2_c,
        "fine_dra": dra_f,
        "fine_ddec": ddec_f,
        "fine_chi2": chi2_f,
    }


def load_btsettl_grid() -> Dict[int, pd.DataFrame]:
    models = {}
    for p in sorted(glob.glob(f"{WORKDIR}/calibs/bt_settl/btsettl_*_g5.0.csv")):
        teff = int(os.path.basename(p).split("_")[1])
        models[teff] = pd.read_csv(p)
    return models


def fit_btsettl_photosphere(
    spec_bin: pd.DataFrame,
    bt_grid: Dict[int, pd.DataFrame],
    fit_lam_max: float = 2.40,
) -> dict:
    """Fit M-dwarf photosphere exclusively at lambda <= fit_lam_max (0.75-2.40 um, D1-D3)
    using solar BT-Settl grid, then predict photospheric flux across 0.75-5.00 um.
    """
    fit_df = spec_bin[
        (spec_bin["lambda_um"] <= fit_lam_max)
        & np.isfinite(spec_bin["flux_uJy"])
        & np.isfinite(spec_bin["flux_err_uJy"])
        & (spec_bin["flux_err_uJy"] > 0)
    ].copy()
    if len(fit_df) < 8 or not bt_grid:
        return {"ok": False}

    lam_fit = fit_df["lambda_um"].values
    flx_fit = fit_df["flux_uJy"].values
    err_fit = fit_df["flux_err_uJy"].values
    w_fit = 1.0 / (err_fit ** 2)

    best = None
    for teff, mdf in sorted(bt_grid.items()):
        mod_f = np.interp(lam_fit, mdf["lambda_um"].values, mdf["fnu_rel"].values)
        scale = float(np.sum(w_fit * mod_f * flx_fit) / np.sum(w_fit * mod_f * mod_f))
        if scale <= 0:
            continue
        chi2 = float(np.sum(w_fit * ((flx_fit - scale * mod_f) ** 2)))
        dof = max(1, len(fit_df) - 1)
        if best is None or chi2 < best["chi2"]:
            best = {
                "ok": True,
                "teff_btsettl": teff,
                "scale": scale,
                "chi2": chi2,
                "chi2_red": chi2 / dof,
                "dof": dof,
                "mdf": mdf,
            }
    if best is None:
        return {"ok": False}

    mdf = best["mdf"]
    sc = best["scale"]
    best["predict_fn"] = lambda lam: float(sc * np.interp(lam, mdf["lambda_um"].values, mdf["fnu_rel"].values))

    # Compute excess metrics across full binned spectrum in D4 (2.4-3.8), D5 (3.8-4.4), D6 (4.4-5.0), and D4-6 combined.
    all_lam = spec_bin["lambda_um"].values
    pred_all = sc * np.interp(all_lam, mdf["lambda_um"].values, mdf["fnu_rel"].values)
    resid_all = spec_bin["flux_uJy"].values - pred_all
    err_all = spec_bin["flux_err_uJy"].values
    stat_all = spec_bin["flux_err_stat_uJy"].values

    spec_out = spec_bin.copy()
    spec_out["bt_pred_uJy"] = pred_all
    spec_out["bt_resid_uJy"] = resid_all
    spec_out["bt_resid_sigma"] = resid_all / err_all
    best["spec_with_model"] = spec_out

    for name, l0, l1 in [("d4", 2.42, 3.82), ("d5", 3.82, 4.42), ("d6", 4.42, 5.02), ("d46", 2.42, 5.02)]:
        m = (all_lam >= l0) & (all_lam <= l1) & np.isfinite(resid_all) & np.isfinite(err_all) & (err_all > 0)
        if np.sum(m) >= 2:
            # Systematic 3% photosphere error correlates across adjacent bins inside D4-D6, so compute both statistical and total-error S/N.
            w_stat = 1.0 / (stat_all[m] ** 2)
            mean_exc = float(np.sum(w_stat * resid_all[m]) / np.sum(w_stat))
            err_stat = float(1.0 / np.sqrt(np.sum(w_stat)))
            # Correlated photosphere/calibration uncertainty (~3% of predicted photosphere + 3% of signal)
            err_sys = float(0.03 * np.median(pred_all[m]))
            err_tot = float(np.hypot(err_stat, err_sys))
            best[f"{name}_exc_uJy"] = mean_exc
            best[f"{name}_err_stat_uJy"] = err_stat
            best[f"{name}_err_tot_uJy"] = err_tot
            best[f"{name}_snr_stat"] = mean_exc / err_stat
            best[f"{name}_snr_tot"] = mean_exc / err_tot
            best[f"{name}_frac_exc"] = mean_exc / float(np.median(pred_all[m]))
        else:
            best[f"{name}_exc_uJy"] = np.nan
            best[f"{name}_snr_tot"] = np.nan
    return best


def scan_redshifted_33_pah(spec_with_model: pd.DataFrame, z_min: float = 0.0, z_max: float = 0.50) -> dict:
    """Matched-filter scan for a narrow 3.3 um PAH emission bump (FWHM/lam ~ 0.028)
    on top of smooth polynomial local continuum in 2.45-5.00 um residuals.
    """
    sub = spec_with_model[(spec_with_model["lambda_um"] >= 2.45) & (spec_with_model["lambda_um"] <= 5.00)].copy()
    if len(sub) < 10:
        return {"ok": False}
    lam = sub["lambda_um"].values
    y = sub["bt_resid_uJy"].values
    e_stat = sub["flux_err_stat_uJy"].values
    w = 1.0 / (np.hypot(e_stat, 0.02 * np.abs(sub["flux_uJy"].values)) ** 2)

    z_grid = np.linspace(z_min, z_max, 101)
    best_snr = -99.0
    best_z = np.nan
    best_amp = np.nan
    best_lam_c = np.nan
    snr_curve = []

    for z in z_grid:
        lam_c = 3.29 * (1.0 + z)
        if lam_c > 4.92 or lam_c < 2.65:
            snr_curve.append(np.nan)
            continue
        sig_l = 0.015 * lam_c  # FWHM ~ 3.5% in observed frame (matches PAH 3.29 um + D4/D6 R~35-128)
        prof = np.exp(-0.5 * ((lam - lam_c) / sig_l) ** 2)
        # Fit [1, (lam - lam_c), prof] simultaneously on local window +-0.5 um around lam_c.
        loc = np.abs(lam - lam_c) <= 0.65
        if np.sum(loc) < 6 or np.sum(prof[loc] > 0.3) < 2:
            snr_curve.append(np.nan)
            continue
        A = np.column_stack([np.ones(np.sum(loc)), lam[loc] - lam_c, prof[loc]])
        Aw = A * w[loc, None]
        try:
            cov = np.linalg.inv(A.T @ Aw)
            theta = cov @ (Aw.T @ y[loc])
            amp = float(theta[2])
            amp_err = float(np.sqrt(cov[2, 2]))
            snr = amp / amp_err if amp_err > 0 else 0.0
        except Exception:
            snr = 0.0
            amp = 0.0
        snr_curve.append(snr)
        if snr > best_snr:
            best_snr = snr
            best_z = float(z)
            best_amp = amp
            best_lam_c = float(lam_c)

    return {
        "ok": True,
        "best_z": best_z,
        "best_lam_um": best_lam_c,
        "best_amp_uJy": best_amp,
        "best_snr": float(best_snr),
        "z0_snr": float(snr_curve[0]) if len(snr_curve) and np.isfinite(snr_curve[0]) else np.nan,
    }


def extract_multi_source_spectrum(
    patches: List[dict],
    companion_coords_deg: List[Tuple[str, float, float]],
    add_3pct_floor: bool = True,
) -> Dict[str, pd.DataFrame]:
    """Run forced ePSF photometry modeling Target + candidate Legacy/VMC/radio priors + Gaia neighbors + sky.
    Returns dict mapping 'Target' and each companion label to raw unbinned photometry DataFrames.
    """
    out_rows = {"Target": []}
    for clbl, _, _ in companion_coords_deg:
        out_rows[clbl] = []

    for p in patches:
        wh, ww = p["wh"], p["ww"]
        wcs = p["wcs"]
        x0, y0 = p["x0"], p["y0"]
        epsf = p["epsf"]
        sub_img = p["sub_img_raw"]
        bad_w = p["bad_w"]
        w = p["w"]
        conv = p["conv"]

        cols = []
        labels_fit = ["Target"]
        p_t, xll_t, yll_t = eng.render_epsf_stamp_centered(epsf, p["tx"] - x0, p["ty"] - y0, stamp_size=11, unit_flux=True)
        cols.append(eng._place_stamp_in_window(p_t, xll_t, yll_t, wh, ww).ravel())

        for clbl, cra, cdec in companion_coords_deg:
            cxp, cyp = wcs.world_to_pixel_values(cra, cdec)
            p_c, xll_c, yll_c = eng.render_epsf_stamp_centered(epsf, float(cxp) - x0, float(cyp) - y0, stamp_size=11, unit_flux=True)
            placed = eng._place_stamp_in_window(p_c, xll_c, yll_c, wh, ww)
            if np.sum(placed * (w.reshape(wh, ww) > 0)) > 1e-3:
                cols.append(placed.ravel())
                labels_fit.append(clbl)

        for nc in p["neigh_cols"]:
            cols.append(nc)
        cols.append(np.ones(wh * ww, dtype=np.float64))

        A = np.column_stack(cols)
        d_vec = np.where(bad_w, 0.0, sub_img).ravel()
        Aw = A * w[:, None]
        try:
            cov = np.linalg.pinv(A.T @ Aw, rcond=1e-6)
            theta = cov @ (Aw.T @ d_vec)
        except np.linalg.LinAlgError:
            continue

        for idx, flbl in enumerate(labels_fit):
            f_mjy = float(theta[idx])
            var_mjy = float(cov[idx, idx])
            if not (np.isfinite(f_mjy) and np.isfinite(var_mjy) and var_mjy > 0):
                continue
            f_uJy = f_mjy * conv
            dof = max(1, np.count_nonzero(w) - A.shape[1])
            scale = max(1., np.sum(w * (d_vec - A @ theta)**2) / dof)
            fe_stat = float(np.sqrt(var_mjy * scale) * conv)
            fe_tot = float(np.hypot(fe_stat, 0.03 * abs(f_uJy))) if add_3pct_floor else fe_stat
            out_rows[flbl].append({
                "filename": p["filename"],
                "release": p["release"],
                "det": p["det"],
                "mjd": p["mjd"],
                "lambda_um": p["lambda_um"],
                "dlambda_um": p["dlambda_um"],
                "flux_uJy": f_uJy,
                "flux_err_uJy": fe_tot,
                "flux_err_stat_uJy": fe_stat,
                "bad_core": False,
                "ap25_corr_uJy": np.nan,
            })

    return {k: pd.DataFrame(v).sort_values("lambda_um").reset_index(drop=True) if v else pd.DataFrame() for k, v in out_rows.items()}
