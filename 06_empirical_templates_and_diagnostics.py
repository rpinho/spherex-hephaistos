#!/usr/bin/env python3
"""Step 6: Empirical Negative-Control Photosphere Comparison, (Teff, Av) Extinction Fits,
Differential Astrometric Vectors (D56-D23, D4-D23), and Candidate F WISE-W4 Peak Check.
"""
import glob
import json
import os
from importlib.machinery import SourceFileLoader

import astropy.coordinates as coord
import astropy.units as u
import numpy as np
import pandas as pd
from astropy.io import fits
from astropy.wcs import WCS

from pathlib import Path

WORKDIR = str(Path(__file__).resolve().parent)
cm = SourceFileLoader("cm", f"{WORKDIR}/02b_centroid_and_models.py").load_module()

# Wang & Chen (2019) / Gordon+2023 mean NIR/MIR Milky Way extinction law A_lam / A_V
EXT_LAM = np.array([0.55, 0.75, 0.90, 1.10, 1.25, 1.65, 2.20, 3.00, 3.60, 4.50, 5.20])
EXT_ALAM_AV = np.array([1.000, 0.650, 0.480, 0.330, 0.260, 0.160, 0.095, 0.060, 0.045, 0.032, 0.025])


def fit_btsettl_with_av(spec_bin: pd.DataFrame, bt_grid: dict, fit_lam_max: float = 2.40) -> dict:
    fit_df = spec_bin[
        (spec_bin["lambda_um"] <= fit_lam_max)
        & np.isfinite(spec_bin["flux_uJy"])
        & np.isfinite(spec_bin["flux_err_uJy"])
        & (spec_bin["flux_err_uJy"] > 0)
    ].copy()
    lam_fit = fit_df["lambda_um"].values
    flx_fit = fit_df["flux_uJy"].values
    w_fit = 1.0 / (fit_df["flux_err_uJy"].values ** 2)
    alam_av_fit = np.interp(lam_fit, EXT_LAM, EXT_ALAM_AV)

    best = None
    for teff, mdf in sorted(bt_grid.items()):
        if teff < 2600 or teff > 4200:
            continue
        base_f = np.interp(lam_fit, mdf["lambda_um"].values, mdf["fnu_rel"].values)
        for av in np.arange(0.0, 2.51, 0.25):
            mod_f = base_f * (10.0 ** (-0.4 * av * alam_av_fit))
            sc = float(np.sum(w_fit * mod_f * flx_fit) / np.sum(w_fit * mod_f * mod_f))
            if sc <= 0:
                continue
            chi2 = float(np.sum(w_fit * ((flx_fit - sc * mod_f) ** 2)))
            dof = max(1, len(fit_df) - 2)
            if best is None or chi2 < best["chi2"]:
                best = {"teff": teff, "av": float(av), "scale": sc, "chi2": chi2, "chi2_red": chi2 / dof, "mdf": mdf}

    all_lam = spec_bin["lambda_um"].values
    alam_av_all = np.interp(all_lam, EXT_LAM, EXT_ALAM_AV)
    pred_all = best["scale"] * np.interp(all_lam, best["mdf"]["lambda_um"].values, best["mdf"]["fnu_rel"].values) * (10.0 ** (-0.4 * best["av"] * alam_av_all))
    resid_all = spec_bin["flux_uJy"].values - pred_all
    stat_all = spec_bin["flux_err_stat_uJy"].values
    out = {"teff": best["teff"], "av": best["av"], "chi2_red": best["chi2_red"], "pred": pred_all, "resid": resid_all}
    for name, l0, l1 in [("d4", 2.42, 3.82), ("d5", 3.82, 4.42), ("d6", 4.42, 5.02)]:
        m = (all_lam >= l0) & (all_lam <= l1) & np.isfinite(resid_all) & np.isfinite(stat_all) & (stat_all > 0)
        w = 1.0 / (stat_all[m] ** 2)
        exc = float(np.sum(w * resid_all[m]) / np.sum(w))
        es = float(1.0 / np.sqrt(np.sum(w)))
        et = float(np.hypot(es, 0.03 * np.median(pred_all[m])))
        out[f"{name}_exc"] = exc
        out[f"{name}_snr_tot"] = exc / et
        out[f"{name}_frac"] = exc / float(np.median(pred_all[m]))
    return out


def build_empirical_mdwarf_template(keys):
    dfs = []
    for k in keys:
        p = f"{WORKDIR}/spectra/{k}_binned.csv"
        if not os.path.exists(p):
            continue
        df = pd.read_csv(p)
        # Normalize each NegCtrl to mean flux=1.0 across 1.15-2.30 um (D2-3 clean high-SNR continuum).
        m = (df["lambda_um"] >= 1.15) & (df["lambda_um"] <= 2.30) & np.isfinite(df["flux_uJy"])
        norm = float(np.average(df.loc[m, "flux_uJy"], weights=1.0 / (df.loc[m, "flux_err_stat_uJy"] ** 2)))
        s = df[["lambda_um", "flux_uJy", "flux_err_stat_uJy"]].copy()
        s["flux_norm"] = s["flux_uJy"] / norm
        s["err_norm"] = s["flux_err_stat_uJy"] / norm
        s["key"] = k
        dfs.append(s)
    # Bin onto standard wavelength grid from first DF
    lam_grid = dfs[0]["lambda_um"].values
    rows = []
    for l in lam_grid:
        vals, ws = [], []
        for s in dfs:
            sub = s[np.abs(s["lambda_um"] - l) <= 0.03]
            if len(sub) > 0 and np.isfinite(sub["flux_norm"].iloc[0]) and sub["err_norm"].iloc[0] > 0:
                vals.append(sub["flux_norm"].iloc[0])
                ws.append(1.0 / (sub["err_norm"].iloc[0] ** 2))
        if len(ws) >= 2:
            vals, ws = np.array(vals), np.array(ws)
            mu = float(np.sum(ws * vals) / np.sum(ws))
            sig_scat = float(np.std(vals, ddof=1) / np.sqrt(len(vals))) if len(vals) > 1 else 0.02
            sig_stat = float(1.0 / np.sqrt(np.sum(ws)))
            rows.append({"lambda_um": l, "tmpl_norm": mu, "tmpl_err": max(sig_stat, sig_scat)})
    return pd.DataFrame(rows)


def compare_empirical(spec_bin: pd.DataFrame, tmpl: pd.DataFrame, av: float = 0.0) -> dict:
    m_s = (spec_bin["lambda_um"] >= 1.15) & (spec_bin["lambda_um"] <= 2.35) & np.isfinite(spec_bin["flux_uJy"])
    lam_s = spec_bin.loc[m_s, "lambda_um"].values
    flx_s = spec_bin.loc[m_s, "flux_uJy"].values
    err_s = spec_bin.loc[m_s, "flux_err_uJy"].values
    t_s = np.interp(lam_s, tmpl["lambda_um"].values, tmpl["tmpl_norm"].values) * (10.0 ** (-0.4 * av * np.interp(lam_s, EXT_LAM, EXT_ALAM_AV)))
    w = 1.0 / (err_s ** 2)
    sc = float(np.sum(w * t_s * flx_s) / np.sum(w * t_s * t_s))

    all_lam = spec_bin["lambda_um"].values
    pred = sc * np.interp(all_lam, tmpl["lambda_um"].values, tmpl["tmpl_norm"].values) * (10.0 ** (-0.4 * av * np.interp(all_lam, EXT_LAM, EXT_ALAM_AV)))
    resid = spec_bin["flux_uJy"].values - pred
    stat = spec_bin["flux_err_stat_uJy"].values
    terr = sc * np.interp(all_lam, tmpl["lambda_um"].values, tmpl["tmpl_err"].values)

    res = {}
    for name, l0, l1 in [("d4", 2.42, 3.82), ("d5", 3.82, 4.42), ("d6", 4.42, 5.02), ("d46", 2.42, 5.02)]:
        m = (all_lam >= l0) & (all_lam <= l1) & np.isfinite(resid) & np.isfinite(stat) & (stat > 0)
        wm = 1.0 / (stat[m] ** 2)
        exc = float(np.sum(wm * resid[m]) / np.sum(wm))
        es = float(1.0 / np.sqrt(np.sum(wm)))
        et = float(np.hypot(es, np.hypot(np.median(terr[m]), 0.02 * np.median(pred[m]))))
        res[f"{name}_exc"] = exc
        res[f"{name}_snr"] = exc / et
        res[f"{name}_frac"] = exc / float(np.median(pred[m]))
    return res


def analyze_differential_centroids():
    print("\n=== MODEL-INDEPENDENT DIFFERENTIAL ASTROMETRY (D56 - D23 & D4 - D23) ===")
    rows = []
    for p in sorted(glob.glob(f"{WORKDIR}/centroids/*_summary.json")):
        s = {name:(np.nan if val is None else val) for name,val in json.load(open(p)).items()}
        k = s["key"]
        if "cent_D23_best_dra_arcsec" not in s or "cent_D56_best_dra_arcsec" not in s:
            continue
        if any(s.get(f'cent_{band}_boundary',False) for band in ('D4','D56','D23')):
            print(f'{k}: censored differential; see band flags in master table')
            continue
        # Differential vector D56 - D23
        d56_ra = s["cent_D56_best_dra_arcsec"] - s["cent_D23_best_dra_arcsec"]
        d56_dec = s["cent_D56_best_ddec_arcsec"] - s["cent_D23_best_ddec_arcsec"]
        e56_ra = np.hypot(s["cent_D56_sig_ra_arcsec"], s["cent_D23_sig_ra_arcsec"])
        e56_dec = np.hypot(s["cent_D56_sig_dec_arcsec"], s["cent_D23_sig_dec_arcsec"])
        off56 = float(np.hypot(d56_ra, d56_dec))
        sig56 = float(np.sqrt((d56_ra / e56_ra) ** 2 + (d56_dec / e56_dec) ** 2))
        pa56 = float(np.rad2deg(np.arctan2(d56_ra, d56_dec)) % 360.0)

        # Differential vector D4 - D23
        d4_ra = s["cent_D4_best_dra_arcsec"] - s["cent_D23_best_dra_arcsec"]
        d4_dec = s["cent_D4_best_ddec_arcsec"] - s["cent_D23_best_ddec_arcsec"]
        e4_ra = np.hypot(s["cent_D4_sig_ra_arcsec"], s["cent_D23_sig_ra_arcsec"])
        e4_dec = np.hypot(s["cent_D4_sig_dec_arcsec"], s["cent_D23_sig_dec_arcsec"])
        off4 = float(np.hypot(d4_ra, d4_dec))
        sig4 = float(np.sqrt((d4_ra / e4_ra) ** 2 + (d4_dec / e4_dec) ** 2))

        rows.append({
            "key": k,
            "D4-23_dra": round(d4_ra, 3), "D4-23_ddec": round(d4_dec, 3), "D4-23_off": round(off4, 3), "D4-23_sig": round(sig4, 1),
            "D56-23_dra": round(d56_ra, 3), "D56-23_ddec": round(d56_dec, 3), "D56-23_off": round(off56, 3), "D56-23_sig": round(sig56, 1), "PA56_deg": round(pa56, 0),
            "D46res_dra": round(s.get("cent_D46_resid_best_dra_arcsec", np.nan), 2),
            "D46res_ddec": round(s.get("cent_D46_resid_best_ddec_arcsec", np.nan), 2),
            "D46res_sig_pos": round(s.get("cent_D46_resid_offset_snr_chi2", np.nan), 1),
            "D46res_pk_snr": round(s.get("cent_D46_resid_snr_peak", np.nan), 1),
        })
    df = pd.DataFrame(rows)
    print(df.to_string(index=False))


def inspect_f_w4_peak():
    ra_f, dec_f = 78.443807, -25.186534
    cos_dec = np.cos(np.deg2rad(dec_f))
    fp4 = glob.glob(f"{WORKDIR}/cutouts_wise/F_w4_*.fits")[0]
    with fits.open(fp4, memmap=False) as hdul:
        img = hdul[0].data.astype(np.float64)
        hdr = hdul[0].header
        wcs = WCS(hdr)
    ny, nx = img.shape
    yy, xx = np.mgrid[0:ny, 0:nx]
    xf, yf = wcs.world_to_pixel_values(ra_f, dec_f)
    rr = np.hypot(xx - xf, yy - yf) * 1.375
    sky = float(np.median(img[(rr >= 30) & (rr <= 60)]))
    sub = img - sky
    # Find max pixel inside r <= 30\"
    mask = rr <= 30.0
    iy, ix = np.unravel_index(np.argmax(np.where(mask, sub, -1e9)), sub.shape)
    pra, pdec = wcs.pixel_to_world_values(ix, iy)
    dra = (float(pra) - ra_f) * cos_dec * 3600.0
    ddec = (float(pdec) - dec_f) * 3600.0
    print(f"\n[F W4 Peak <=30\"] RA={float(pra):.6f} Dec={float(pdec):.6f} (dRA={dra:+.2f}\", dDec={ddec:+.2f}\", sep={np.hypot(dra,ddec):.2f}\")")
    # Also find local peaks > 3.5*MAD inside r <= 30\"
    mad = float(1.4826 * np.median(np.abs(img[(rr >= 30) & (rr <= 60)] - sky)))
    from scipy.ndimage import maximum_filter
    loc_max = (sub == maximum_filter(sub, size=7)) & (rr <= 35.0) & (sub > 3.0 * mad)
    ys, xs = np.where(loc_max)
    for py, px in zip(ys, xs):
        rra, rdec = wcs.pixel_to_world_values(px, py)
        da = (float(rra) - ra_f) * cos_dec * 3600.0
        dd = (float(rdec) - dec_f) * 3600.0
        print(f"  W4 local peak ({sub[py,px]/mad:.1f}sig/px): RA={float(rra):.6f} Dec={float(rdec):.6f} | dRA={da:+.1f}\" dDec={dd:+.1f}\" sep={np.hypot(da,dd):.1f}\"")


def main():
    bt_grid = cm.load_btsettl_grid()
    clean_ctrls = ["NegCtrl_01", "NegCtrl_02", "NegCtrl_03", "NegCtrl_05", "NegCtrl_10"]
    tmpl = build_empirical_mdwarf_template(clean_ctrls)
    print(f"[Empirical M-dwarf template built from {len(clean_ctrls)} clean NegCtrls, n_ch={len(tmpl)}]")

    targets = ["NegCtrl_01", "NegCtrl_02", "NegCtrl_03", "NegCtrl_05", "NegCtrl_09", "NegCtrl_10",
               "A", "B", "C", "D", "E", "F", "G"]
    rows = []
    for k in targets:
        p = f"{WORKDIR}/spectra/{k}_binned.csv"
        if not os.path.exists(p):
            continue
        sb = pd.read_csv(p)
        av_res = fit_btsettl_with_av(sb, bt_grid)
        # Leave-one-out template for clean controls.
        if k in clean_ctrls:
            t_use = build_empirical_mdwarf_template([c for c in clean_ctrls if c != k])
        else:
            t_use = tmpl
        emp0 = compare_empirical(sb, t_use, av=0.0)
        emp_av = compare_empirical(sb, t_use, av=av_res["av"])
        rows.append({
            "key": k,
            "bt_Teff": av_res["teff"], "bt_Av": av_res["av"], "chi2r": round(av_res["chi2_red"], 2),
            "btAv_d4_exc": round(av_res["d4_exc"], 1), "btAv_d4_sig": round(av_res["d4_snr_tot"], 1),
            "btAv_d6_exc": round(av_res["d6_exc"], 1), "btAv_d6_sig": round(av_res["d6_snr_tot"], 1),
            "empAv_d4_exc": round(emp_av["d4_exc"], 1), "empAv_d4_sig": round(emp_av["d4_snr"], 1),
            "empAv_d6_exc": round(emp_av["d6_exc"], 1), "empAv_d6_sig": round(emp_av["d6_snr"], 1),
            "emp0_d6_sig": round(emp0["d6_snr"], 1),
        })
    print("\n=== (Teff, Av) BT-Settl + Empirical Quiet M-Dwarf Comparison ===")
    print(pd.DataFrame(rows).to_string(index=False))

    analyze_differential_centroids()
    inspect_f_w4_peak()


if __name__ == "__main__":
    main()
