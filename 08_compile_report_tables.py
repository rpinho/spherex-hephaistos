#!/usr/bin/env python3
"""Compile exact verified summary tables across all SPHEREx extractions,
BT-Settl (Teff, Av) fits, empirical NegCtrl comparisons, differential centroids,
dipole-free offset tests, Gaia DR4, Legacy DR10, CatWISE2020, and Radio catalogs.
"""
import glob
import json
import os
from importlib.machinery import SourceFileLoader

import numpy as np
import pandas as pd

from pathlib import Path

WORKDIR = str(Path(__file__).resolve().parent)
diag = SourceFileLoader("diag", f"{WORKDIR}/06_empirical_templates_and_diagnostics.py").load_module()
cm = SourceFileLoader("cm", f"{WORKDIR}/02b_centroid_and_models.py").load_module()


def compile_tables():
    bt_grid = cm.load_btsettl_grid()
    clean_ctrls = ["NegCtrl_01", "NegCtrl_02", "NegCtrl_03", "NegCtrl_05", "NegCtrl_10"]
    tmpl = diag.build_empirical_mdwarf_template(clean_ctrls)

    dr4 = pd.read_csv(f"{WORKDIR}/catalogs/hephaistos_gaia_dr4.csv", dtype={"source_id": np.int64})
    neg = pd.read_csv(f"{WORKDIR}/negative_controls.csv", dtype={"source_id": np.int64})
    aw = pd.read_csv(f"{WORKDIR}/catalogs/hephaistos_allwise.csv")
    df_test = pd.read_csv(f"{WORKDIR}/centroids/dipole_free_d46_test.csv") if os.path.exists(f"{WORKDIR}/centroids/dipole_free_d46_test.csv") else pd.DataFrame()

    keys = ["A", "B", "C", "D", "E", "F", "G", "H", "I", "J",
            *[f'NegCtrl_{index:02d}' for index in range(1,len(neg)+1)],
            "PosCtrl_Debris_CH", "PosCtrl_PAH_W0735", "PosCtrl_PAH_IRAS16329"]

    rows = []
    for k in keys:
        sp = f"{WORKDIR}/centroids/{k}_summary.json"
        if not os.path.exists(sp):
            raise FileNotFoundError(sp)
        s = {name:(np.nan if val is None else val) for name,val in json.load(open(sp)).items()}
        row = {
            "key": k,
            "kind": s.get("kind"),
            "n_raw": s.get("n_raw"),
            "n_patches": s.get("n_patches"),
            "G": round(s["phot_g_mean_mag"], 2) if np.isfinite(s.get("phot_g_mean_mag", np.nan)) else np.nan,
            "BP_RP": round(s["bp_rp"], 2) if np.isfinite(s.get("bp_rp", np.nan)) else np.nan,
            "teff_bt": s.get("bt_teff_btsettl", np.nan),
            "chi2r_zero":round(s.get('bt_chi2_red',np.nan),2),
            "d4_exc": round(s.get("bt_d4_exc_uJy", np.nan), 1),
            "d4_sig": round(s.get("bt_d4_snr_tot", np.nan), 1),
            "d6_exc": round(s.get("bt_d6_exc_uJy", np.nan), 1),
            "d6_sig": round(s.get("bt_d6_snr_tot", np.nan), 1),
            "pah_lam": round(s.get("pah_best_lam_um", np.nan), 3) if np.isfinite(s.get("pah_best_lam_um", np.nan)) else np.nan,
            "pah_sig": round(s.get("pah_best_snr", np.nan), 1) if np.isfinite(s.get("pah_best_snr", np.nan)) else np.nan,
        }
        # Av fit & empirical comparison
        bp = f"{WORKDIR}/spectra/{k}_binned.csv"
        if os.path.exists(bp) and s.get("kind") != "pos_pah":
            sb = pd.read_csv(bp)
            av = diag.fit_btsettl_with_av(sb, bt_grid)
            t_use = diag.build_empirical_mdwarf_template([c for c in clean_ctrls if c != k]) if k in clean_ctrls else tmpl
            emp = diag.compare_empirical(sb, t_use, av=av["av"])
            row.update({
                "av_bt": av["av"], "av_teff": av["teff"], "av_chi2r": round(av["chi2_red"], 2),
                "av_d4_exc":round(av['d4_exc'],1), "av_d6_exc":round(av['d6_exc'],1),
                "model_domain":'outside M grid; diagnostic only' if k=='PosCtrl_Debris_CH' else 'M grid',
                "av_d4_sig": round(av["d4_snr_tot"], 1), "av_d6_sig": round(av["d6_snr_tot"], 1),
                "emp_d4_sig": round(emp["d4_snr"], 1), "emp_d6_sig": round(emp["d6_snr"], 1),
            })
        # Differential centroids
        bands=('D1','D23','D4','D56','D46_resid','D56_resid')
        for band in bands:
            if f'cent_{band}_best_dra_arcsec' in s:
                row[f'{band}_boundary']=s[f'cent_{band}_boundary']
                for axis in ('dra','ddec'):
                    row[f'{band}_{axis}']=round(s[f'cent_{band}_best_{axis}_arcsec'],3)
        if 'D56_boundary' in row and not (row['D23_boundary'] or row['D56_boundary']):
            dx = s["cent_D56_best_dra_arcsec"] - s["cent_D23_best_dra_arcsec"]
            dy = s["cent_D56_best_ddec_arcsec"] - s["cent_D23_best_ddec_arcsec"]
            ex = np.hypot(s["cent_D56_sig_ra_arcsec"], s["cent_D23_sig_ra_arcsec"])
            ey = np.hypot(s["cent_D56_sig_dec_arcsec"], s["cent_D23_sig_dec_arcsec"])
            row["d56_23_mas"] = round(1000.0 * np.hypot(dx, dy), 1)
            row["d56_23_sig"] = round(float(np.sqrt((dx/ex)**2 + (dy/ey)**2)), 1)
            for floor in (45,50,60):
                row[f'd56_23_sig_floor{floor}']=round(np.hypot(dx/np.hypot(ex,floor/1000),dy/np.hypot(ey,floor/1000)),2)
            row["d56_23_pa"] = round(float(np.rad2deg(np.arctan2(dx, dy)) % 360.0), 0)

        if 'D4_boundary' in row and not (row['D23_boundary'] or row['D4_boundary']):
            dx4 = s["cent_D4_best_dra_arcsec"] - s["cent_D23_best_dra_arcsec"]
            dy4 = s["cent_D4_best_ddec_arcsec"] - s["cent_D23_best_ddec_arcsec"]
            ex4 = np.hypot(s["cent_D4_sig_ra_arcsec"], s["cent_D23_sig_ra_arcsec"])
            ey4 = np.hypot(s["cent_D4_sig_dec_arcsec"], s["cent_D23_sig_dec_arcsec"])
            row["d4_23_mas"] = round(1000.0 * np.hypot(dx4, dy4), 1)
            row["d4_23_sig"] = round(float(np.sqrt((dx4/ex4)**2 + (dy4/ey4)**2)), 1)

        if "cent_D46_resid_best_offset_arcsec" in s:
            row["res46_dra"] = round(s["cent_D46_resid_best_dra_arcsec"], 2)
            row["res46_ddec"] = round(s["cent_D46_resid_best_ddec_arcsec"], 2)
            row["res46_off"] = round(s["cent_D46_resid_best_offset_arcsec"], 2)
            row["res46_sig_pos"] = round(s["cent_D46_resid_offset_snr_chi2"], 1)
            row["res46_pk_snr"] = round(s["cent_D46_resid_snr_peak"], 1)
        if "deblended_d6_snr_tot" in s:
            row["deb_d4_sig"] = round(s["deblended_d4_snr_tot"], 1)
            row["deb_d6_sig"] = round(s["deblended_d6_snr_tot"], 1)
        if len(df_test) and k in set(df_test["key"]):
            dr = df_test[df_test["key"] == k].iloc[0]
            row["df2_sep"] = dr["sep_comp"]
            row["df2_sig"] = dr["sig_comp"]
            row["df2_f"] = dr["f_comp_uJy"]
            row['df2_boundary']=dr['boundary']
            row['df2_dra']=dr.dRA_comp
            row['df2_ddec']=dr.dDec_comp
        elif s['kind']!='pos_pah':
            raise ValueError(f'Missing 06b row: {k}')
        rows.append(row)

    out_df = pd.DataFrame(rows)
    metrics=['res46_sig_pos','res46_pk_snr','d4_23_sig','d56_23_sig','d56_23_sig_floor50','df2_sig','pah_sig','d4_sig','d6_sig','av_d4_sig','av_d6_sig','emp_d4_sig','emp_d6_sig']
    for metric in metrics:
        for index,row in out_df.iterrows():
            null=out_df.loc[(out_df.kind=='neg_ctrl') & (out_df.key!=row.key),metric].dropna()
            if len(null) and np.isfinite(row[metric]):
                out_df.loc[index,metric+'_upper_rank_p']=(1+(null>=row[metric]).sum())/(1+len(null))
    return out_df


def main():
    out_df=compile_tables()
    out_df.to_csv(f"{WORKDIR}/master_summary_table.csv", index=False)
    print(out_df.to_string(index=False))


if __name__ == "__main__":
    main()
