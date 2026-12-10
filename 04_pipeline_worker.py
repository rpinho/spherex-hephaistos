#!/usr/bin/env python3
"""Step 4: Unified SPHEREx Spectral + Sub-Pixel Astrometric Analysis Worker.

For any list of target keys (NegCtrl_*, PosCtrl_*, or Hephaistos A-J):
1. Loads SPHEREx cutouts into memory once via preload_target_patches().
2. Runs Gaia-deblended forced ePSF photometry (+ aperture photometry r=1.5, 2.5 px)
   and bins into nominal 102 SPHEREx channels (~17 per detector D1-D6).
3. Fits solar BT-Settl M-dwarf photospheres purely on 0.75-2.40 um (D1-D3) and
   quantifies 2.4-5.0 um excess in D4, D5, D6, and D4-6 combined.
4. Runs matched-filter scan for redshifted 3.3 um PAH (z = 0.0 - 0.50).
5. Runs two-stage sub-pixel joint astrometric centroiding in:
   - D1 (0.75-1.12 um)
   - D2-3 (1.12-2.42 um)
   - D4 (2.42-3.82 um)
   - D5-6 (3.82-5.02 um)
   - D4-6_excess (2.42-5.02 um after subtracting Gaia-anchored BT-Settl photosphere)
6. Runs companion-deblended forced photometry (when Legacy/VMC/Radio companions
   exist within 0.5"-10") to estimate signed fluxes conditional on positional priors.
"""
import io
import json
import os
import sys
import time
from importlib.machinery import SourceFileLoader

import astropy.coordinates as coord
import astropy.units as u
import numpy as np
import pandas as pd
import requests

from pathlib import Path

WORKDIR = str(Path(__file__).resolve().parent)
eng = SourceFileLoader("eng", f"{WORKDIR}/02_spherex_photometry_engine.py").load_module()
cm = SourceFileLoader("cm", f"{WORKDIR}/02b_centroid_and_models.py").load_module()
pilot = SourceFileLoader("pilot", f"{WORKDIR}/03_pilot_controls.py").load_module()

GAIA_TAP = "https://gea.esac.esa.int/tap-server/tap/sync"

os.makedirs(f"{WORKDIR}/spectra", exist_ok=True)
os.makedirs(f"{WORKDIR}/centroids", exist_ok=True)


def get_target_catalog() -> dict:
    """Return metadata dictionary keyed by NegCtrl_*, PosCtrl_*, and Hephaistos A-J."""
    out = {}
    dr4 = pd.read_csv(f"{WORKDIR}/catalogs/hephaistos_gaia_dr4.csv", dtype={"source_id": np.int64})
    for r in dr4.to_dict("records"):
        r["kind"] = "hephaistos"
        out[r["label"]] = r

    neg = pd.read_csv(f"{WORKDIR}/negative_controls.csv", dtype={"source_id": np.int64})
    for i, r in enumerate(neg.to_dict("records")):
        r["kind"] = "neg_ctrl"
        if not np.isfinite(r.get("ref_epoch", np.nan)):
            r["ref_epoch"] = 2017.5
        if not np.isfinite(r.get("pmra", np.nan)):
            r["pmra"] = 0.0
        if not np.isfinite(r.get("pmdec", np.nan)):
            r["pmdec"] = 0.0
        out[f"NegCtrl_{i+1:02d}"] = r

    # Positive controls
    ch = pd.read_csv(Path(WORKDIR)/'catalogs/debris_gaia.csv', dtype={'source_id':np.int64}).to_dict('records')[0]
    ch["kind"] = "pos_debris"
    out["PosCtrl_Debris_CH"] = ch

    out["PosCtrl_PAH_W0735"] = {
        "source_id": -1, "ra": 113.7701419, "dec": -59.7701115,
        "pmra": 0.0, "pmdec": 0.0, "ref_epoch": 2010.5, "kind": "pos_pah",
    }
    out["PosCtrl_PAH_IRAS16329"] = {
        "source_id": -2, "ra": 246.8368449, "dec": 82.7607835,
        "pmra": 0.0, "pmdec": 0.0, "ref_epoch": 2010.5, "kind": "pos_pah",
    }
    return out


def get_dr4_neighbors(ra: float, dec: float, cache_df: pd.DataFrame = None) -> pd.DataFrame:
    if cache_df is not None and len(cache_df) > 0:
        c0 = coord.SkyCoord(ra=ra * u.deg, dec=dec * u.deg)
        seps = coord.SkyCoord(ra=cache_df["ra"].values * u.deg, dec=cache_df["dec"].values * u.deg).separation(c0).arcsec
        sub = cache_df[seps <= 60.0].copy()
        if len(sub) > 0:
            return sub
    sql = f"SELECT source_id, ref_epoch, ra, dec, pmra, pmdec, parallax, phot_g_mean_mag, bp_rp FROM gaiadr4.gaia_source WHERE 1=CONTAINS(POINT('ICRS',ra,dec), CIRCLE('ICRS',{ra},{dec},0.017))"
    archive = Path(WORKDIR)/'catalogs'/f'neighbors_{ra:.7f}_{dec:.7f}.csv'
    if archive.exists():
        return pd.read_csv(archive, dtype={'source_id': np.int64})
    r = requests.post(GAIA_TAP, data={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": sql}, timeout=45)
    r.raise_for_status()
    table = pd.read_csv(io.StringIO(r.text), dtype={"source_id": np.int64})
    if 'source_id' not in table:
        raise ValueError(r.text[:200])
    archive.write_text(r.text)
    return table


def get_known_companions(key: str, ls_df: pd.DataFrame) -> list:
    """Return list of (comp_label, ra, dec) for candidate IR/radio/archival priors within 9.8\"."""
    comps = []
    if key in set(ls_df["target_label"]):
        sub = ls_df[(ls_df["target_label"] == key) & (ls_df["sep_arcsec"] >= 0.8) & (ls_df["sep_arcsec"] <= 9.5)].copy()
        if len(sub) > 0:
            w1_u = sub["flux_w1"].values * 3.631
            w2_u = sub["flux_w2"].values * 3.631
            iv3 = sub["flux_ivar_w3"].values
            s3 = np.where(iv3 > 0, sub["flux_w3"].values * np.sqrt(iv3), 0.0)
            keep = (w1_u >= 15.0) | (w2_u >= 15.0) | (s3 >= 3.0)
            sub = sub[keep | ((key in ('F','G','B')) & (sub.sep_arcsec<=8.9))].sort_values("sep_arcsec")
            for _, row in sub.iterrows():
                comps.append((f"LS_{int(row['ls_id'])}_{row['sep_arcsec']:.1f}as", float(row["ra"]), float(row["dec"])))
    if key == "B":
        # Prefer RACS_high (smaller offset uncertainty, ~2.1\" E of star B at J2025.5)
        c_racs = coord.SkyCoord("03h56m03.998s", "-40d31m49.12s", frame="icrs")
        comps.append(("RACS_high_J0356", float(c_racs.ra.deg), float(c_racs.dec.deg)))
    elif key == "C":
        c_vmc = coord.SkyCoord("04h56m03.25s", "-74d10m10.66s", frame="icrs")
        comps.append(("VMC_J045603", float(c_vmc.ra.deg), float(c_vmc.dec.deg)))
    elif key == "D":
        comps.append(("JWST_D_gal", 351.9638354, 5.1074602))
    elif key == "E":
        c_ew3 = coord.SkyCoord("04h02m07.747s", "-10d54m39.89s", frame="icrs")
        comps.append(("E_W3_sb", float(c_ew3.ra.deg), float(c_ew3.dec.deg)))
    elif key == "F":
        # Include CatWISE J051346.94-251119.2 at 9.72\" SE (W1-W2=+0.58)
        comps.append(("CatW_J051346p9_SE", 78.445614, -25.188683))
    elif key == "G":
        # Exact EVN VLBI AGN core J2335-0004 (de-duplicate LS_10995464177457226 if close)
        comps = [c for c in comps if "10995464177457226" not in c[0]]
        comps.append(("EVN_AGN_J2335", 353.886836, -0.073630))
    elif key == "J":
        comps.append(("J_uncat_NW", 128.0684, 14.7058))
    return comps


def analyze_target(key: str, info: dict, calibs, bt_grid: dict, neigh_cache: pd.DataFrame, ls_df: pd.DataFrame):
    t0 = time.time()
    print(f"\n{'='*70}\nANALYZING {key} (RA={info['ra']:.6f}, Dec={info['dec']:.6f})", flush=True)

    # Ensure cutouts exist
    manifest_p = f"{WORKDIR}/cutouts/{key}/manifest.csv"
    if not os.path.exists(manifest_p):
        eng.download_cutouts_for_target(key, info["ra"], info["dec"], size_deg=0.04, max_workers=1, strip_epsf=True)
    else:
        mf = pd.read_csv(manifest_p)
        missing = sum(not (Path(manifest_p).parent / name).exists() for name in mf.filename)
        if missing > 0:
            raise RuntimeError(f'{key}: {missing} missing cutouts; complete download first')

    neigh = get_dr4_neighbors(info["ra"], info["dec"], cache_df=neigh_cache)

    # 1. Extract standard Gaia-deblended raw + binned spectrum (reuse if already extracted cleanly)
    raw_p = f"{WORKDIR}/spectra/{key}_raw.csv"
    bin_p = f"{WORKDIR}/spectra/{key}_binned.csv"
    if os.path.exists(raw_p) and os.path.exists(bin_p) and os.environ.get('REFIT_RAW')!='1':
        spec_raw = pd.read_csv(raw_p)
        spec_bin = pd.read_csv(bin_p)
    else:
        spec_raw = eng.extract_target_spectrum(key, info, neigh, calibs)
        spec_raw.to_csv(raw_p, index=False)
        spec_bin = pilot.bin_spectrum(spec_raw)
        spec_bin.to_csv(bin_p, index=False)

    # 2. Preload in-memory patches once for fast centroiding + companion deblending
    patches = cm.preload_target_patches(key, info, neigh, calibs, win_half=10)
    print(f"  [{key}] raw={len(spec_raw)} pts, binned={len(spec_bin)} ch, centroid_patches={len(patches)}", flush=True)

    summary = {
        "key": key,
        "kind": info.get("kind", "unknown"),
        "source_id": int(info.get("source_id", -1)),
        "ra": float(info["ra"]),
        "dec": float(info["dec"]),
        "phot_g_mean_mag": float(info.get("phot_g_mean_mag", np.nan)),
        "bp_rp": float(info.get("bp_rp", np.nan)),
        "n_raw": int(len(spec_raw)),
        "n_binned": int(len(spec_bin)),
        "n_patches": int(len(patches)),
    }

    # 3. BT-Settl photosphere fit on 0.75-2.40 um (stellar targets)
    bt_res = {"ok": False}
    if info.get("kind") != "pos_pah":
        bt_res = cm.fit_btsettl_photosphere(spec_bin, bt_grid, fit_lam_max=2.40)
        if bt_res.get("ok"):
            bt_res["spec_with_model"].to_csv(f"{WORKDIR}/spectra/{key}_btfit.csv", index=False)
            for k_b in ["teff_btsettl", "chi2_red", "d4_exc_uJy", "d4_err_tot_uJy", "d4_snr_stat", "d4_snr_tot", "d4_frac_exc",
                        "d5_exc_uJy", "d5_err_tot_uJy", "d5_snr_stat", "d5_snr_tot", "d5_frac_exc",
                        "d6_exc_uJy", "d6_err_tot_uJy", "d6_snr_stat", "d6_snr_tot", "d6_frac_exc",
                        "d46_exc_uJy", "d46_err_tot_uJy", "d46_snr_stat", "d46_snr_tot", "d46_frac_exc"]:
                if k_b in bt_res:
                    summary[f"bt_{k_b}"] = float(bt_res[k_b]) if bt_res[k_b] is not None else np.nan
            pah_res = cm.scan_redshifted_33_pah(bt_res["spec_with_model"])
            if pah_res.get("ok"):
                for kp in ["best_z", "best_lam_um", "best_amp_uJy", "best_snr", "z0_snr"]:
                    summary[f"pah_{kp}"] = pah_res[kp]
            print(f"  [{key}] BT-Settl Teff={bt_res['teff_btsettl']}K (chi2r={bt_res['chi2_red']:.2f}) | "
                  f"D4_exc={bt_res['d4_exc_uJy']:+.1f} uJy ({bt_res['d4_snr_tot']:+.1f}sig) | "
                  f"D6_exc={bt_res['d6_exc_uJy']:+.1f} uJy ({bt_res['d6_snr_tot']:+.1f}sig) | "
                  f"PAH_scan_max={pah_res.get('best_snr', np.nan):.1f}sig @ {pah_res.get('best_lam_um', np.nan):.3f}um", flush=True)
    else:
        # For PAH galaxies, compute 3.3um PAH over linear continuum directly
        sb = spec_bin.copy()
        sb["bt_resid_uJy"] = sb["flux_uJy"]
        pah_res = cm.scan_redshifted_33_pah(sb, z_min=0.0, z_max=0.10)
        if pah_res.get("ok"):
            for kp in ["best_z", "best_lam_um", "best_amp_uJy", "best_snr", "z0_snr"]:
                summary[f"pah_{kp}"] = pah_res[kp]
            print(f"  [{key}] Gal PAH scan max={pah_res['best_snr']:.1f}sig @ {pah_res['best_lam_um']:.3f}um (z={pah_res['best_z']:.3f})", flush=True)

    # 4. Two-stage sub-pixel joint astrometric centroids across D1, D2-3, D4, D5-6 + residual D4-6 and D5-6
    band_specs = [
        ("D1", 0.75, 1.12, None, 5.0, 0.5),
        ("D23", 1.12, 2.42, None, 5.0, 0.5),
        ("D4", 2.42, 3.82, None, 5.0, 0.5),
        ("D56", 3.82, 5.02, None, 5.0, 0.5),
    ]
    if bt_res.get("ok"):
        band_specs.append(("D46_resid", 2.42, 5.02, bt_res["predict_fn"], 4.5, 0.45))
        band_specs.append(("D56_resid", 3.82, 5.02, bt_res["predict_fn"], 4.5, 0.45))

    for blabel, l0, l1, sub_fn, cmax, cstep in band_specs:
        res = cm.fast_joint_centroid_band(
            patches, l0, l1, subtract_flux_uJy_fn=sub_fn,
            coarse_max_arcsec=cmax, coarse_step_arcsec=cstep,
            fine_half_arcsec=0.5, fine_step_arcsec=0.04,
        )
        if res.get("ok"):
            for ck in ["n_exp", "boundary", "best_dra_arcsec", "best_ddec_arcsec", "best_offset_arcsec",
                       "sig_ra_arcsec", "sig_dec_arcsec", "sig_rad_arcsec", "offset_snr_chi2",
                       "best_flux_uJy", "best_ferr_uJy", "snr_peak", "flux_at_zero_uJy",
                       "delta_chi2_zero_vs_best", "delta_chi2_best_vs_null"]:
                summary[f"cent_{blabel}_{ck}"] = res[ck]
            print(f"  [{key}] Centroid {blabel:9s}: n={res['n_exp']:3d} dRA={res['best_dra_arcsec']:+.3f} "
                  f"dDec={res['best_ddec_arcsec']:+.3f}\" (off={res['best_offset_arcsec']:.3f}+-{res['sig_rad_arcsec']:.3f}\", "
                  f"dchi2_0={res['delta_chi2_zero_vs_best']:.2f}, pk_snr={res['snr_peak']:.1f})", flush=True)

    # 5. Companion-deblended forced ePSF extraction if Legacy/VMC/Radio companions are known
    comps = get_known_companions(key, ls_df)
    if comps:
        multi = cm.extract_multi_source_spectrum(patches, comps)
        t_bin = pilot.bin_spectrum(multi["Target"])
        t_bin.to_csv(f"{WORKDIR}/spectra/{key}_deblended_target_binned.csv", index=False)
        bt_deb = cm.fit_btsettl_photosphere(t_bin, bt_grid, fit_lam_max=2.40) if info.get("kind") != "pos_pah" else {"ok": False}
        if bt_deb.get("ok"):
            summary["deblended_d4_exc_uJy"] = bt_deb["d4_exc_uJy"]
            summary["deblended_d4_snr_tot"] = bt_deb["d4_snr_tot"]
            summary["deblended_d6_exc_uJy"] = bt_deb["d6_exc_uJy"]
            summary["deblended_d6_snr_tot"] = bt_deb["d6_snr_tot"]
            print(f"  [{key}] DEBLENDED Star D4_exc={bt_deb['d4_exc_uJy']:+.1f} ({bt_deb['d4_snr_tot']:+.1f}sig) | "
                  f"D6_exc={bt_deb['d6_exc_uJy']:+.1f} ({bt_deb['d6_snr_tot']:+.1f}sig)", flush=True)
        for clbl, _, _ in comps:
            cdf = multi.get(clbl, pd.DataFrame())
            if len(cdf) > 0:
                cbin = pilot.bin_spectrum(cdf)
                cbin.to_csv(f"{WORKDIR}/spectra/{key}_comp_{clbl}_binned.csv", index=False)
                c46 = cbin[(cbin.lambda_um >= 2.42) & (cbin.lambda_um < 5.02)]
                if len(c46) > 0:
                    mf46, me46 = companion_mean(c46)
                    summary.setdefault('companion_d46', {})[clbl] = [mf46, me46]
                    print(f"    -> Companion {clbl}: D4-6 mean={mf46:+.1f}+-{me46:.1f} uJy (SNR={mf46/me46:.1f})", flush=True)

    if key in ('B','G'):
        if key=='B':
            alt=pd.read_csv(Path(WORKDIR)/'catalogs/hephaistos_casda_racs.csv').query("target=='B' and survey=='RACS_mid'").iloc[0]
            alternative=('RACS_mid_J0356',alt.ra,alt.dec)
        else:
            alt=ls_df[ls_df.ls_id==10995464177457226].iloc[0]
            alternative=(f'LS_{alt.ls_id}_{alt.sep_arcsec:.1f}as',alt.ra,alt.dec)
        fit=cm.extract_multi_source_spectrum(patches,comps[:-1]+[alternative]); label=alternative[0]
        alternate=pilot.bin_spectrum(fit[label]); alternate.to_csv(Path(WORKDIR)/f'spectra/{key}_comp_{label}_binned.csv',index=False)
        summary['alternate_prior']=label
    with open(f"{WORKDIR}/centroids/{key}_summary.json", "w") as f:
        json.dump({name:None if isinstance(val,float) and not np.isfinite(val) else val for name,val in summary.items()}, f, indent=2,allow_nan=False)
    print(f"  [{key}] Finished in {time.time() - t0:.1f}s", flush=True)


def companion_mean(bins):
    weights = 1 / bins.flux_err_stat_uJy.to_numpy()**2
    flux = bins.flux_uJy.to_numpy()
    mean = np.average(flux, weights=weights)
    scale = max(1., np.sum(weights*(flux-mean)**2)/max(1, len(flux)-1))
    return float(mean), float(np.hypot(np.sqrt(scale/weights.sum()), .03*mean))


def main():
    keys = sys.argv[1:]
    if not keys:
        print("Usage: 04_pipeline_worker.py KEY1 KEY2 ...")
        return
    calibs = eng.CalibrationBank()
    bt_grid = cm.load_btsettl_grid()
    cat = get_target_catalog()
    neigh_cache = pd.read_csv(f"{WORKDIR}/catalogs/gaia_dr4_neighbors_60arcsec.csv", dtype={"source_id": np.int64}) if os.path.exists(f"{WORKDIR}/catalogs/gaia_dr4_neighbors_60arcsec.csv") else None
    ls_df = pd.read_csv(f"{WORKDIR}/catalogs/hephaistos_legacy_dr10.csv") if os.path.exists(f"{WORKDIR}/catalogs/hephaistos_legacy_dr10.csv") else pd.DataFrame(columns=["target_label"])

    for k in keys:
        if k not in cat:
            print(f"[SKIP] Unknown key {k}", flush=True)
            continue
        analyze_target(k, cat[k], calibs, bt_grid, neigh_cache, ls_df)


if __name__ == "__main__":
    main()
