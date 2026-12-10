#!/usr/bin/env python3
"""Step 1: Retrieve exact Gaia DR3/DR4 records, DR4 auxiliary/variability/environment tables,
nearby Gaia DR4 neighbor catalogs (within 60 arcsec), AllWISE/2MASS photometry,
DESI Legacy Survey DR10 Tractor + unWISE forced photometry, and radio cross-checks
for all 10 Project Hephaistos candidates (A-G primary, H-J secondary).
"""
import io
import json
import os
import requests
import pandas as pd
from astropy.coordinates import SkyCoord
import astropy.units as u

from pathlib import Path

WORKDIR = str(Path(__file__).resolve().parent)
os.makedirs(f"{WORKDIR}/catalogs", exist_ok=True)

CANDIDATES = [
    ("A", 3496509309189181184),
    ("B", 4843191593270342656),
    ("C", 4649396037451459712),
    ("D", 2660349163149053824),
    ("E", 3190232820489766656),
    ("F", 2956570141274256512),
    ("G", 2644370304260053376),
    ("H", 2437221214075471744),
    ("I", 3854090071297359616),
    ("J", 651765552072217216),
]

GAIA_TAP = "https://gea.esac.esa.int/tap-server/tap/sync"
IRSA_TAP = "https://irsa.ipac.caltech.edu/TAP/sync"
NOIRLAB_TAP = "https://datalab.noirlab.edu/tap/sync"


def tap_csv(url, sql, timeout=60):
    r = requests.post(
        url,
        data={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": sql},
        timeout=timeout,
    )
    r.raise_for_status()
    if r.text.lstrip().startswith("<"):
        raise RuntimeError(f"TAP XML/error: {r.text[:600]}")
    return pd.read_csv(io.StringIO(r.text))


def main():
    ids_str = ",".join(str(sid) for _, sid in CANDIDATES)
    lbl_map = {sid: lbl for lbl, sid in CANDIDATES}

    # 1. Gaia DR4 main source table
    sql_dr4 = f"""
    SELECT source_id, ref_epoch, ra, dec, ra_error, dec_error,
           parallax, parallax_error, pmra, pmra_error, pmdec, pmdec_error,
           ruwe, astrometric_excess_noise, astrometric_n_good_obs_al,
           ipd_gof_harmonic_amplitude, ipd_frac_multi_peak, ipd_frac_odd_win,
           phot_g_n_obs, phot_g_mean_mag, phot_g_mean_flux_over_error,
           phot_bp_mean_mag, phot_rp_mean_mag, bp_rp,
           phot_variable_flag, phot_variable_score, phot_variable_best_class,
           teff, radial_velocity, radial_velocity_error
    FROM gaiadr4.gaia_source
    WHERE source_id IN ({ids_str})
    """
    df_dr4 = tap_csv(GAIA_TAP, sql_dr4)
    df_dr4["label"] = df_dr4["source_id"].map(lbl_map)
    df_dr4 = df_dr4.sort_values("label").reset_index(drop=True)
    df_dr4.to_csv(f"{WORKDIR}/catalogs/hephaistos_gaia_dr4.csv", index=False)
    print("Gaia DR4 rows:", len(df_dr4))
    print(df_dr4[["label", "source_id", "ra", "dec", "parallax", "ruwe", "phot_g_mean_mag", "bp_rp", "phot_variable_flag", "phot_variable_score", "phot_variable_best_class"]].to_string(index=False))

    # 2. Check Gaia DR4 auxiliary tables
    aux_tables = [
        "gaiadr4.vari_summary",
        "gaiadr4.vari_classifier_result",
        "gaiadr4.vari_flaring_star",
        "gaiadr4.vari_rotation_modulation",
        "gaiadr4.vari_yso",
        "gaiadr4.nss_two_body_orbit",
        "gaiadr4.nss_acceleration_astro",
        "gaiadr4.gaia_source_environment",
        "gaiadr4.ap_class",
        "gaiadr4.ap_class_ir",
        "gaiadr4.all_source_flags",
    ]
    aux_hits = {}
    for tbl in aux_tables:
        try:
            df_aux = tap_csv(GAIA_TAP, f"SELECT * FROM {tbl} WHERE source_id IN ({ids_str})", timeout=30)
            aux_hits[tbl] = len(df_aux)
            if len(df_aux) > 0:
                df_aux["label"] = df_aux["source_id"].map(lbl_map)
                df_aux.to_csv(f"{WORKDIR}/catalogs/{tbl.replace('.', '_')}.csv", index=False)
                print(f"  {tbl}: {len(df_aux)} matches -> {df_aux['label'].tolist()}")
        except Exception as e:
            print(f"  {tbl}: err={str(e)[:120]}")
    with open(f"{WORKDIR}/catalogs/dr4_aux_summary.json", "w") as f:
        json.dump(aux_hits, f, indent=2)

    # 3. Gaia DR3 comparison
    sql_dr3 = f"""
    SELECT source_id, ra, dec, parallax, parallax_error, pmra, pmdec,
           ruwe, astrometric_excess_noise, astrometric_excess_noise_sig,
           ipd_gof_harmonic_amplitude, ipd_frac_multi_peak, non_single_star,
           phot_g_mean_mag, bp_rp, phot_variable_flag, teff_gspphot
    FROM gaiadr3.gaia_source
    WHERE source_id IN ({ids_str})
    """
    df_dr3 = tap_csv(GAIA_TAP, sql_dr3)
    df_dr3["label"] = df_dr3["source_id"].map(lbl_map)
    df_dr3.sort_values("label").to_csv(f"{WORKDIR}/catalogs/hephaistos_gaia_dr3.csv", index=False)

    # 4. AllWISE + 2MASS + Gaia DR4 neighbors + Legacy DR10 per candidate
    allwise_rows = []
    tmass_rows = []
    ls_rows = []
    neighbors_all = []

    for _, row in df_dr4.iterrows():
        lbl = row["label"]
        ra, dec = float(row["ra"]), float(row["dec"])
        c_star = SkyCoord(ra=ra * u.deg, dec=dec * u.deg)

        # Gaia DR4 neighbors within 60 arcsec (0.017 deg)
        qn = f"""
        SELECT source_id, ref_epoch, ra, dec, ra_error, dec_error, pmra, pmdec, parallax,
               phot_g_mean_mag, bp_rp, ruwe
        FROM gaiadr4.gaia_source
        WHERE 1 = CONTAINS(POINT('ICRS', ra, dec), CIRCLE('ICRS', {ra}, {dec}, 0.017))
        """
        dfn = tap_csv(GAIA_TAP, qn)
        dfn["target_label"] = lbl
        seps = SkyCoord(ra=dfn["ra"].values * u.deg, dec=dfn["dec"].values * u.deg).separation(c_star).arcsec
        dfn["sep_arcsec"] = seps
        neighbors_all.append(dfn)

        # AllWISE within 10 arcsec
        qw = f"""
        SELECT designation, ra, dec, sigra, sigdec,
               w1mpro, w1sigmpro, w1snr, w2mpro, w2sigmpro, w2snr,
               w3mpro, w3sigmpro, w3snr, w4mpro, w4sigmpro, w4snr,
               cc_flags, ext_flg, var_flg, ph_qual,
               j_m_2mass, j_msig_2mass, h_m_2mass, h_msig_2mass, k_m_2mass, k_msig_2mass
        FROM allwise_p3as_psd
        WHERE 1 = CONTAINS(POINT('ICRS', ra, dec), CIRCLE('ICRS', {ra}, {dec}, 0.003))
        """
        dfw = tap_csv(IRSA_TAP, qw)
        if len(dfw) > 0:
            dfw["target_label"] = lbl
            dfw["sep_arcsec"] = SkyCoord(ra=dfw["ra"].values * u.deg, dec=dfw["dec"].values * u.deg).separation(c_star).arcsec
            allwise_rows.append(dfw)

        # 2MASS within 10 arcsec
        qt = f"""
        SELECT designation, ra, dec, j_m, j_cmsig, h_m, h_cmsig, k_m, k_cmsig, ph_qual
        FROM fp_psc
        WHERE 1 = CONTAINS(POINT('ICRS', ra, dec), CIRCLE('ICRS', {ra}, {dec}, 0.003))
        """
        dft = tap_csv(IRSA_TAP, qt)
        if len(dft) > 0:
            dft["target_label"] = lbl
            dft["sep_arcsec"] = SkyCoord(ra=dft["ra"].values * u.deg, dec=dft["dec"].values * u.deg).separation(c_star).arcsec
            tmass_rows.append(dft)

        # NOIRLab Legacy DR10 Tractor within 12 arcsec
        try:
            ql = f"""
            SELECT ls_id, release, brickid, objid, type, ra, dec,
                   flux_g, flux_r, flux_i, flux_z, flux_w1, flux_w2, flux_w3, flux_w4,
                   flux_ivar_g, flux_ivar_r, flux_ivar_i, flux_ivar_z,
                   flux_ivar_w1, flux_ivar_w2, flux_ivar_w3, flux_ivar_w4,
                   sersic, shape_r, gaia_phot_g_mean_mag, ref_id
            FROM ls_dr10.tractor
            WHERE 1 = CONTAINS(POINT('ICRS', ra, dec), CIRCLE('ICRS', {ra}, {dec}, 0.0035))
            """
            dfl = tap_csv(NOIRLAB_TAP, ql, timeout=30)
            if len(dfl) > 0:
                dfl["target_label"] = lbl
                dfl["sep_arcsec"] = SkyCoord(ra=dfl["ra"].values * u.deg, dec=dfl["dec"].values * u.deg).separation(c_star).arcsec
                ls_rows.append(dfl)
        except Exception as e:
            print(f"Legacy DR10 err for {lbl}: {e}")

    pd.concat(neighbors_all, ignore_index=True).to_csv(f"{WORKDIR}/catalogs/gaia_dr4_neighbors_60arcsec.csv", index=False)
    if allwise_rows:
        pd.concat(allwise_rows, ignore_index=True).to_csv(f"{WORKDIR}/catalogs/hephaistos_allwise.csv", index=False)
    if tmass_rows:
        pd.concat(tmass_rows, ignore_index=True).to_csv(f"{WORKDIR}/catalogs/hephaistos_2mass.csv", index=False)
    if ls_rows:
        pd.concat(ls_rows, ignore_index=True).to_csv(f"{WORKDIR}/catalogs/hephaistos_legacy_dr10.csv", index=False)
    print("Saved all catalog cross-checks.")


if __name__ == "__main__":
    main()
