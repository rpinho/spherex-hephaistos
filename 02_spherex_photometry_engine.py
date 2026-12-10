#!/usr/bin/env python3
"""SPHEREx Level-2 Cutout Downloader, Forced-ePSF Photometry, Aperture Photometry,
and Sub-pixel Multi-Exposure Joint Astrometric Centroid Engine.

Implements the official IPAC/IRSA SPHEREx Explanatory Supplement §3.3
forced-photometry algorithm using the DR1/QR3 effective PSFs (ePSFs),
solid-angle pixel maps, spectral WCS (CWAVE/CBAND), ZODI subtraction +
local sky simultaneous linear solve, and exact bad-pixel bitmasking.
"""
import concurrent.futures
import io
import os
import time
import warnings
from typing import Dict, List, Optional, Tuple

import astropy.coordinates as coord
import astropy.units as u
import numpy as np
import pandas as pd
import requests
from astropy.io import fits
from astropy.nddata import Cutout2D
from astropy.table import Table
from astropy.time import Time
from astropy.wcs import WCS, FITSFixedWarning
from photutils.aperture import CircularAperture, aperture_photometry
from photutils.psf import ImagePSF

warnings.filterwarnings("ignore", category=FITSFixedWarning)

from pathlib import Path

WORKDIR = str(Path(__file__).resolve().parent)
CALIBS_DIR = f"{WORKDIR}/calibs"
CUTOUTS_DIR = f"{WORKDIR}/cutouts"

# Exact SPHEREx Flag bit definitions (spx_flags.py)
FLAG_BITS = {
    "TRANSIENT": 1 << 0,
    "OVERFLOW": 1 << 1,
    "SUR_ERROR": 1 << 2,
    "PHANTOM": 1 << 4,
    "REFERENCE": 1 << 5,
    "NONFUNC": 1 << 6,
    "DICHROIC": 1 << 7,
    "MISSING_DATA": 1 << 9,
    "HOT": 1 << 10,
    "COLD": 1 << 11,
    "FULLSAMPLE": 1 << 12,
    "SUR_MISMATCH": 1 << 13,
    "PHANMISS": 1 << 14,
    "NONLINEAR": 1 << 15,
    "VAR_UNDER": 1 << 16,
    "PERSIST": 1 << 17,
    "PERSIST_UNK": 1 << 18,
    "OUTLIER": 1 << 19,
    "CROSSTALK": 1 << 20,
    "SOURCE": 1 << 21,
    "GHOST": 1 << 22,
    "GHOST_FPA": 1 << 23,
    "GHOST_EXT": 1 << 24,
    "STREAK": 1 << 25,
    "BLOOM": 1 << 26,
    "SNOWBALL": 1 << 27,
    "HALO": 1 << 28,
    "SATELLITE_HALO": 1 << 29,
}

# Exactly matches perform_forced_photometry.py lines 668-670
IGNORE_PIXEL_FLAGS = (
    FLAG_BITS["SUR_ERROR"] | FLAG_BITS["NONFUNC"] | FLAG_BITS["MISSING_DATA"]
    | FLAG_BITS["HOT"] | FLAG_BITS["COLD"] | FLAG_BITS["NONLINEAR"]
    | FLAG_BITS["PERSIST"] | FLAG_BITS["BLOOM"] | FLAG_BITS["SNOWBALL"]
    | FLAG_BITS["HALO"] | FLAG_BITS["SATELLITE_HALO"]
)

# Exactly matches tractor_utils.py lines 764-769
BAD_PIXEL_FLAGS = (
    FLAG_BITS["TRANSIENT"] | FLAG_BITS["OVERFLOW"] | FLAG_BITS["SUR_ERROR"]
    | FLAG_BITS["NONFUNC"] | FLAG_BITS["DICHROIC"] | FLAG_BITS["MISSING_DATA"]
    | FLAG_BITS["HOT"] | FLAG_BITS["COLD"] | FLAG_BITS["NONLINEAR"]
    | FLAG_BITS["CROSSTALK"] | FLAG_BITS["GHOST"] | FLAG_BITS["GHOST_FPA"]
    | FLAG_BITS["GHOST_EXT"] | FLAG_BITS["STREAK"] | FLAG_BITS["PERSIST"]
    | FLAG_BITS["BLOOM"] | FLAG_BITS["SNOWBALL"] | FLAG_BITS["HALO"]
    | FLAG_BITS["SATELLITE_HALO"]
)

ARCSEC2_TO_UFLUX_PER_MJYSR = float((1.0 * u.MJy / u.sr).to(u.uJy / u.arcsec**2).value)


class CalibrationBank:
    """In-memory cache of DR1 and QR3 static SPHEREx calibrations per detector."""

    def __init__(self, calibs_dir: str = CALIBS_DIR):
        self.sapm: Dict[Tuple[str, int], np.ndarray] = {}
        self.cwave: Dict[Tuple[str, int], np.ndarray] = {}
        self.cband: Dict[Tuple[str, int], np.ndarray] = {}
        self.epsf_table: Dict[Tuple[str, int], Table] = {}
        self.epsf_ovs: Dict[Tuple[str, int], Tuple[int, int]] = {}
        self.epsf_models: Dict[Tuple[str, int, int], ImagePSF] = {}

        for rel in ["dr1", "qr3"]:
            for det in range(1, 7):
                p_sapm = f"{calibs_dir}/{rel}_solid_angle_pixel_map_D{det}.fits"
                p_wcs = f"{calibs_dir}/{rel}_spectral_wcs_D{det}.fits"
                p_epsf = f"{calibs_dir}/{rel}_epsf_D{det}.fits"
                if not (os.path.exists(p_sapm) and os.path.exists(p_wcs) and os.path.exists(p_epsf)):
                    continue
                with fits.open(p_sapm) as h:
                    self.sapm[(rel, det)] = h["IMAGE"].data.astype(np.float64)
                with fits.open(p_wcs) as h:
                    self.cwave[(rel, det)] = h["CWAVE"].data.astype(np.float64)
                    self.cband[(rel, det)] = h["CBAND"].data.astype(np.float64)
                with fits.open(p_epsf) as h:
                    hdr = h["EPSF"].header
                    tab = Table(h["EPSF"].data)
                    self.epsf_table[(rel, det)] = tab
                    ovs = (int(hdr.get("OVSMPY", 5)), int(hdr.get("OVSMPX", 5)))
                    self.epsf_ovs[(rel, det)] = ovs
                    for idx in range(len(tab)):
                        self.epsf_models[(rel, det, idx)] = ImagePSF(
                            data=np.asarray(tab["EPSF"][idx], dtype=np.float64),
                            oversampling=ovs,
                        )

    def get_epsf_model(self, rel: str, det: int, x_orig: float, y_orig: float) -> ImagePSF:
        tab = self.epsf_table[(rel, det)]
        d2 = (tab["XCENTER"] - x_orig) ** 2 + (tab["YCENTER"] - y_orig) ** 2
        idx = int(np.argmin(d2))
        return self.epsf_models[(rel, det, idx)]


def render_epsf_stamp_centered(
    epsf_model: ImagePSF,
    x0: float,
    y0: float,
    stamp_size: int = 11,
    unit_flux: bool = True,
) -> Tuple[np.ndarray, int, int]:
    """Exact match to EPSFTractor.render_epsf_stamp_centered in tractor_utils.py."""
    x0 = float(x0)
    y0 = float(y0)
    half = (stamp_size - 1) / 2.0
    x_ll = int(np.floor(x0 - half))
    y_ll = int(np.floor(y0 - half))
    x_centers = x_ll + np.arange(stamp_size)
    y_centers = y_ll + np.arange(stamp_size)
    Y, X = np.meshgrid(y_centers, x_centers, indexing="ij")
    stamp = epsf_model.evaluate(X, Y, flux=1.0, x_0=x0, y_0=y0)
    if unit_flux:
        s = stamp.sum()
        if s > 0 and np.isfinite(s):
            stamp = stamp / s
    return stamp, x_ll, y_ll


def query_spherex_uris(ra: float, dec: float, size_deg: float = 0.04) -> pd.DataFrame:
    """Query IRSA TAP spherex.artifact + spherex.plane for all overlapping L2 cutouts."""
    sql = f"""
    SELECT
        'https://irsa.ipac.caltech.edu/' || a.uri || '?center={ra},{dec}d&size={size_deg}' AS uri,
        a.uri AS rel_uri,
        p.energy_bandpassname,
        p.time_bounds_lower,
        p.time_bounds_upper,
        p.provenance_version
    FROM spherex.artifact a
    JOIN spherex.plane p ON a.planeid = p.planeid
    WHERE 1 = CONTAINS(POINT('ICRS', {ra}, {dec}), p.poly)
    ORDER BY p.time_bounds_lower
    """
    r = requests.post(
        "https://irsa.ipac.caltech.edu/TAP/sync",
        data={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": sql},
        timeout=60,
    )
    r.raise_for_status()
    df = pd.read_csv(io.StringIO(r.text))
    # Infer release prefix ('dr1' or 'qr3') and detector number (1..6)
    df["release"] = df["rel_uri"].str.extract(r"/spherex/([^/]+)/")
    df["det"] = df["energy_bandpassname"].str.extract(r"-D(\d+)").astype(int)
    df["filename"] = df["rel_uri"].apply(lambda s: os.path.basename(str(s)))
    return df


def download_cutouts_for_target(
    target_key: str,
    ra: float,
    dec: float,
    size_deg: float = 0.04,
    max_workers: int = 2,
    strip_epsf: bool = True,
) -> pd.DataFrame:
    """Download all SPHEREx L2 cutouts for a target, stripping redundant EPSF table if requested."""
    tdir = f"{CUTOUTS_DIR}/{target_key}"
    os.makedirs(tdir, exist_ok=True)
    meta_csv = f"{tdir}/manifest.csv"

    df = query_spherex_uris(ra, dec, size_deg=size_deg)
    df["local_path"] = df["filename"].apply(lambda fn: f"cutouts/{target_key}/{fn}")
    df.to_csv(meta_csv, index=False)

    todo = [(row.uri, Path(tdir)/row.filename) for row in df.itertuples() if not (Path(tdir)/row.filename).exists()]
    if not todo:
        return df

    sess = requests.Session()
    adapter = requests.adapters.HTTPAdapter(pool_connections=max_workers + 4, pool_maxsize=max_workers + 4)
    sess.mount("https://", adapter)

    def _dl_one(item):
        uri, out_path = item
        for attempt in range(4):
            try:
                resp = sess.get(uri, timeout=60)
                if resp.status_code != 200:
                    time.sleep(1.0 * (attempt + 1))
                    continue
                if strip_epsf:
                    with fits.open(io.BytesIO(resp.content)) as hdul:
                        keep = [h.copy() for h in hdul if h.name != "EPSF"]
                        fits.HDUList(keep).writeto(out_path, overwrite=True)
                else:
                    with open(out_path, "wb") as f:
                        f.write(resp.content)
                return True
            except Exception:
                time.sleep(1.5 * (attempt + 1))
        return False

    t0 = time.time()
    with concurrent.futures.ThreadPoolExecutor(max_workers=min(4, max_workers)) as ex:
        ok = list(ex.map(_dl_one, todo))
    dt = time.time() - t0
    print(f"[{target_key}] downloaded {sum(ok)}/{len(todo)} cutouts (total {len(df)}) in {dt:.1f}s")
    return df


def propagate_catalog(
    target_ra: float,
    target_dec: float,
    target_pmra: float,
    target_pmdec: float,
    target_ref_epoch: float,
    neighbors_df: Optional[pd.DataFrame],
    obs_mjd: float,
    parallax_mas: float = 0.0,
) -> Tuple[float, float, List[Tuple[float, float]]]:
    """Propagate target and Gaia DR4 neighbor coordinates from ref_epoch to obs_mjd."""
    pmra = 0.0 if not np.isfinite(target_pmra) else float(target_pmra)
    pmdec = 0.0 if not np.isfinite(target_pmdec) else float(target_pmdec)
    ref_ep = 2017.5 if not np.isfinite(target_ref_epoch) else float(target_ref_epoch)
    c0 = coord.SkyCoord(
        ra=target_ra * u.deg,
        dec=target_dec * u.deg,
        pm_ra_cosdec=pmra * u.mas / u.yr,
        pm_dec=pmdec * u.mas / u.yr,
        frame="icrs",
        obstime=Time(ref_ep, format="jyear"),
    )
    c_obs = c0.apply_space_motion(new_obstime=Time(obs_mjd, format="mjd"))
    t_ra, t_dec = float(c_obs.ra.deg), float(c_obs.dec.deg)

    neigh_coords = []
    if neighbors_df is not None and len(neighbors_df) > 0:
        for _, nr in neighbors_df.iterrows():
            n_ra = float(nr["ra"])
            n_dec = float(nr["dec"])
            n_pmra = float(nr["pmra"]) if np.isfinite(nr.get("pmra", np.nan)) else 0.0
            n_pmdec = float(nr["pmdec"]) if np.isfinite(nr.get("pmdec", np.nan)) else 0.0
            n_ep = float(nr.get("ref_epoch", 2017.5))
            cn0 = coord.SkyCoord(
                ra=n_ra * u.deg,
                dec=n_dec * u.deg,
                pm_ra_cosdec=n_pmra * u.mas / u.yr,
                pm_dec=n_pmdec * u.mas / u.yr,
                frame="icrs",
                obstime=Time(n_ep, format="jyear"),
            )
            cn = cn0.apply_space_motion(new_obstime=Time(obs_mjd, format="mjd"))
            neigh_coords.append((float(cn.ra.deg), float(cn.dec.deg)))
    return t_ra, t_dec, neigh_coords


def _place_stamp_in_window(
    stamp: np.ndarray, x_ll: int, y_ll: int, ny: int, nx: int
) -> np.ndarray:
    """Embed a stamp with lower-left corner (x_ll, y_ll) into an array of shape (ny, nx)."""
    out = np.zeros((ny, nx), dtype=np.float64)
    sh, sw = stamp.shape
    x0_dst = max(0, x_ll)
    y0_dst = max(0, y_ll)
    x1_dst = min(nx, x_ll + sw)
    y1_dst = min(ny, y_ll + sh)
    if x1_dst <= x0_dst or y1_dst <= y0_dst:
        return out
    out[y0_dst:y1_dst, x0_dst:x1_dst] = stamp[
        (y0_dst - y_ll) : (y1_dst - y_ll), (x0_dst - x_ll) : (x1_dst - x_ll)
    ]
    return out


def extract_target_spectrum(
    target_key: str,
    target_info: dict,
    neighbors_df: Optional[pd.DataFrame],
    calibs: CalibrationBank,
    win_half: int = 6,
    add_3pct_floor: bool = True,
) -> pd.DataFrame:
    """Run forced ePSF photometry + aperture photometry on every SPHEREx cutout of target."""
    tdir = f"{CUTOUTS_DIR}/{target_key}"
    manifest = pd.read_csv(f"{tdir}/manifest.csv")
    rows = []

    t_ra_ref = float(target_info["ra"])
    t_dec_ref = float(target_info["dec"])
    t_pmra = float(target_info.get("pmra", 0.0))
    t_pmdec = float(target_info.get("pmdec", 0.0))
    t_epoch = float(target_info.get("ref_epoch", 2017.5))

    # Exclude target itself from neighbors_df
    if neighbors_df is not None and len(neighbors_df) > 0:
        sid = target_info.get("source_id", None)
        if sid is not None and "source_id" in neighbors_df.columns:
            neighbors_df = neighbors_df[neighbors_df["source_id"] != sid].copy()
        else:
            c_ref = coord.SkyCoord(ra=t_ra_ref * u.deg, dec=t_dec_ref * u.deg)
            seps = coord.SkyCoord(
                ra=neighbors_df["ra"].values * u.deg,
                dec=neighbors_df["dec"].values * u.deg,
            ).separation(c_ref).arcsec
            neighbors_df = neighbors_df[seps > 0.5].copy()

    for _, mrow in manifest.iterrows():
        fpath = Path(tdir) / mrow["filename"]
        if not os.path.exists(fpath):
            continue
        rel = str(mrow["release"])
        det = int(mrow["det"])

        with fits.open(fpath, memmap=False) as hdul:
            hdr = hdul["IMAGE"].header
            finast = hdr.get("FINAST", 0)
            if finast != 0:
                continue
            img = hdul["IMAGE"].data.astype(np.float64)
            flags = hdul["FLAGS"].data.astype(np.int64)
            var = hdul["VARIANCE"].data.astype(np.float64)
            zodi = hdul["ZODI"].data.astype(np.float64)
            wcs = WCS(hdr)

        ny, nx = img.shape
        mjd_beg = float(hdr.get("MJD-BEG", mrow["time_bounds_lower"]))
        mjd_end = float(hdr.get("MJD-END", mrow["time_bounds_upper"]))
        mjd_mid = 0.5 * (mjd_beg + mjd_end)

        t_ra, t_dec, neigh_coords = propagate_catalog(
            t_ra_ref, t_dec_ref, t_pmra, t_pmdec, t_epoch, neighbors_df, mjd_mid
        )
        tx, ty = wcs.world_to_pixel_values(t_ra, t_dec)
        tx, ty = float(tx), float(ty)
        if not (1.5 < tx < nx - 2.5 and 1.5 < ty < ny - 2.5):
            continue

        # Original 2040x2040 detector pixel coordinates (0-indexed) per spherex_psf.md
        crpix1a = float(hdr["CRPIX1A"])
        crpix2a = float(hdr["CRPIX2A"])
        x_orig = 1.0 + tx - crpix1a
        y_orig = 1.0 + ty - crpix2a
        ix_orig = int(np.clip(np.round(x_orig), 0, 2039))
        iy_orig = int(np.clip(np.round(y_orig), 0, 2039))

        lam_um = float(calibs.cwave[(rel, det)][iy_orig, ix_orig])
        dlam_um = float(calibs.cband[(rel, det)][iy_orig, ix_orig])
        omega_arcsec2 = float(calibs.sapm[(rel, det)][iy_orig, ix_orig])
        epsf_model = calibs.get_epsf_model(rel, det, x_orig, y_orig)

        # Define local fitting window centered on target integer pixel
        cx, cy = int(np.round(tx)), int(np.round(ty))
        x0 = max(0, cx - win_half)
        x1 = min(nx, cx + win_half + 1)
        y0 = max(0, cy - win_half)
        y1 = min(ny, cy + win_half + 1)
        wh, ww = y1 - y0, x1 - x0
        if wh < 7 or ww < 7:
            continue

        # Subtract ZODI background model; residual sky fitted simultaneously as constant
        sub_img = (img - zodi)[y0:y1, x0:x1].copy()
        sub_var = var[y0:y1, x0:x1].copy()
        sub_flg = flags[y0:y1, x0:x1].copy()

        # Check bad pixels & core flags inside r <= 2.5 pix around target
        yy_w, xx_w = np.mgrid[0:wh, 0:ww]
        r2_core = (xx_w - (tx - x0)) ** 2 + (yy_w - (ty - y0)) ** 2
        core_mask = r2_core <= (2.5**2)
        core_flags = sub_flg[core_mask]
        phot_flag = int(np.bitwise_or.reduce(core_flags)) if core_flags.size else 0
        has_bad_core = bool(np.any((core_flags & BAD_PIXEL_FLAGS) != 0))
        has_dichroic_core = bool(np.any((core_flags & FLAG_BITS["DICHROIC"]) != 0))
        has_nonfunc_core = bool(np.any((core_flags & FLAG_BITS["NONFUNC"]) != 0))

        # Mask invalid/ignored pixels in variance weighting (exact match to perform_forced_photometry.py)
        ignore = (sub_flg & IGNORE_PIXEL_FLAGS) != 0
        bad_w = ignore | (~np.isfinite(sub_img)) | (~np.isfinite(sub_var)) | (sub_var <= 0)
        if np.mean(bad_w[core_mask]) > 0.5:
            continue

        w = np.where(bad_w, 0.0, 1.0 / np.where(sub_var > 0, sub_var, 1.0))

        # Build linear design matrix: [target_psf, neighbor_psfs..., const_sky]
        cols = []
        p_t, xll_t, yll_t = render_epsf_stamp_centered(epsf_model, tx - x0, ty - y0, stamp_size=11, unit_flux=True)
        cols.append(_place_stamp_in_window(p_t, xll_t, yll_t, wh, ww).ravel())

        n_neighbors_used = 0
        for n_ra, n_dec in neigh_coords:
            nxp, nyp = wcs.world_to_pixel_values(n_ra, n_dec)
            nxp, nyp = float(nxp), float(nyp)
            if (-2.0 <= nxp - x0 <= ww + 1.0) and (-2.0 <= nyp - y0 <= wh + 1.0):
                p_n, xll_n, yll_n = render_epsf_stamp_centered(
                    epsf_model, nxp - x0, nyp - y0, stamp_size=11, unit_flux=True
                )
                placed = _place_stamp_in_window(p_n, xll_n, yll_n, wh, ww)
                if np.sum(placed * (w > 0)) > 1e-4:
                    cols.append(placed.ravel())
                    n_neighbors_used += 1

        cols.append(np.ones(wh * ww, dtype=np.float64))  # constant local background
        A = np.column_stack(cols)
        d_vec = np.where(bad_w, 0.0, sub_img).ravel()
        w_vec = w.ravel()

        Aw = A * w_vec[:, None]
        ATWA = A.T @ Aw
        ATWd = Aw.T @ d_vec
        try:
            cov = np.linalg.inv(ATWA)
            theta = cov @ ATWd
        except np.linalg.LinAlgError:
            continue

        f_mjysr = float(theta[0])
        var_mjysr = float(cov[0, 0])
        if not (np.isfinite(f_mjysr) and np.isfinite(var_mjysr) and var_mjysr > 0):
            continue
        ferr_mjysr = float(np.sqrt(var_mjysr))
        sky_mjysr = float(theta[-1])

        model = (A @ theta).reshape(wh, ww)
        resid = sub_img - model
        valid_core = core_mask & (~bad_w)
        fit_ql = float(np.mean(np.abs(resid[valid_core]) / np.sqrt(sub_var[valid_core]))) if np.any(valid_core) else np.nan
        valid_all = ~bad_w
        dof = max(1, int(np.sum(valid_all)) - A.shape[1])
        chi2_red = float(np.sum((resid[valid_all] ** 2) / sub_var[valid_all]) / dof)

        conv = ARCSEC2_TO_UFLUX_PER_MJYSR * omega_arcsec2
        flux_uJy = f_mjysr * conv
        flux_err_stat_uJy = ferr_mjysr * conv
        flux_err_uJy = (
            float(np.hypot(flux_err_stat_uJy, 0.03 * abs(flux_uJy)))
            if add_3pct_floor
            else flux_err_stat_uJy
        )

        # Also measure simple circular aperture photometry (r=1.5 and r=2.5 pix) after subtracting neighbor models + local sky.
        img_t_only = sub_img - sky_mjysr
        for k_n in range(1, 1 + n_neighbors_used):
            img_t_only -= theta[k_n] * cols[k_n].reshape(wh, ww)
        ap15 = aperture_photometry(
            img_t_only * conv,
            CircularAperture((tx - x0, ty - y0), r=1.5),
            mask=bad_w,
            method="subpixel",
            subpixels=5,
        )["aperture_sum"][0]
        ap25 = aperture_photometry(
            img_t_only * conv,
            CircularAperture((tx - x0, ty - y0), r=2.5),
            mask=bad_w,
            method="subpixel",
            subpixels=5,
        )["aperture_sum"][0]
        # Theoretical ePSF aperture encircled fraction at r=1.5 and r=2.5 for comparison
        enc15 = float(
            aperture_photometry(
                cols[0].reshape(wh, ww),
                CircularAperture((tx - x0, ty - y0), r=1.5),
                method="subpixel",
                subpixels=5,
            )["aperture_sum"][0]
        )
        enc25 = float(
            aperture_photometry(
                cols[0].reshape(wh, ww),
                CircularAperture((tx - x0, ty - y0), r=2.5),
                method="subpixel",
                subpixels=5,
            )["aperture_sum"][0]
        )

        rows.append(
            {
                "filename": os.path.basename(fpath),
                "release": rel,
                "det": det,
                "mjd": mjd_mid,
                "lambda_um": lam_um,
                "dlambda_um": dlam_um,
                "flux_uJy": flux_uJy,
                "flux_err_uJy": flux_err_uJy,
                "flux_err_stat_uJy": flux_err_stat_uJy,
                "ap15_corr_uJy": float(ap15 / enc15) if enc15 > 0.2 else np.nan,
                "ap25_corr_uJy": float(ap25 / enc25) if enc25 > 0.2 else np.nan,
                "sky_resid_MJysr": sky_mjysr,
                "zodi_MJysr": float(zodi[cy, cx]),
                "omega_arcsec2": omega_arcsec2,
                "fit_ql": fit_ql,
                "chi2_red": chi2_red,
                "n_neighbors": n_neighbors_used,
                "phot_flag": phot_flag,
                "bad_core": has_bad_core,
                "dichroic_core": has_dichroic_core,
                "nonfunc_core": has_nonfunc_core,
                "tx": tx,
                "ty": ty,
                "x_orig": x_orig,
                "y_orig": y_orig,
            }
        )

    out_df = pd.DataFrame(rows).sort_values("lambda_um").reset_index(drop=True)
    return out_df


def joint_astrometric_centroid_band(
    target_key: str,
    target_info: dict,
    neighbors_df: Optional[pd.DataFrame],
    calibs: CalibrationBank,
    lam_min: float,
    lam_max: float,
    subtract_flux_uJy_fn=None,
    grid_max_arcsec: float = 6.0,
    grid_step_arcsec: float = 0.25,
    win_half: int = 7,
) -> dict:
    """Joint multi-exposure sub-pixel centroid fit across all dithered exposures in [lam_min, lam_max].

    If `subtract_flux_uJy_fn` is provided (e.g., photospheric model f_star(lambda)),
    subtracts that known point-source flux at the Gaia star position BEFORE fitting the
    remaining excess emission's centroid (dRA, dDec) relative to the star.
    Otherwise fits the total emission centroid relative to the propagated Gaia star position.
    """
    tdir = f"{CUTOUTS_DIR}/{target_key}"
    manifest = pd.read_csv(f"{tdir}/manifest.csv")

    t_ra_ref = float(target_info["ra"])
    t_dec_ref = float(target_info["dec"])
    t_pmra = float(target_info.get("pmra", 0.0))
    t_pmdec = float(target_info.get("pmdec", 0.0))
    t_epoch = float(target_info.get("ref_epoch", 2017.5))

    if neighbors_df is not None and len(neighbors_df) > 0:
        sid = target_info.get("source_id", None)
        if sid is not None and "source_id" in neighbors_df.columns:
            neighbors_df = neighbors_df[neighbors_df["source_id"] != sid].copy()

    cos_dec = np.cos(np.deg2rad(t_dec_ref))
    dra_grid = np.arange(-grid_max_arcsec, grid_max_arcsec + 1e-9, grid_step_arcsec)
    ddec_grid = np.arange(-grid_max_arcsec, grid_max_arcsec + 1e-9, grid_step_arcsec)

    # Preload qualifying exposure patches
    patches = []
    for _, mrow in manifest.iterrows():
        fpath = Path(tdir) / mrow["filename"]
        if not os.path.exists(fpath):
            continue
        rel = str(mrow["release"])
        det = int(mrow["det"])
        with fits.open(fpath, memmap=False) as hdul:
            hdr = hdul["IMAGE"].header
            if hdr.get("FINAST", 0) != 0:
                continue
            img = hdul["IMAGE"].data.astype(np.float64)
            flags = hdul["FLAGS"].data.astype(np.int64)
            var = hdul["VARIANCE"].data.astype(np.float64)
            zodi = hdul["ZODI"].data.astype(np.float64)
            wcs = WCS(hdr)

        ny, nx = img.shape
        mjd_mid = 0.5 * (float(hdr.get("MJD-BEG", mrow["time_bounds_lower"])) + float(hdr.get("MJD-END", mrow["time_bounds_upper"])))
        t_ra, t_dec, neigh_coords = propagate_catalog(
            t_ra_ref, t_dec_ref, t_pmra, t_pmdec, t_epoch, neighbors_df, mjd_mid
        )
        tx, ty = wcs.world_to_pixel_values(t_ra, t_dec)
        tx, ty = float(tx), float(ty)
        if not (2.5 < tx < nx - 3.5 and 2.5 < ty < ny - 3.5):
            continue

        x_orig = 1.0 + tx - float(hdr["CRPIX1A"])
        y_orig = 1.0 + ty - float(hdr["CRPIX2A"])
        ix_orig = int(np.clip(np.round(x_orig), 0, 2039))
        iy_orig = int(np.clip(np.round(y_orig), 0, 2039))
        lam_um = float(calibs.cwave[(rel, det)][iy_orig, ix_orig])
        if not (lam_min <= lam_um <= lam_max):
            continue

        omega_arcsec2 = float(calibs.sapm[(rel, det)][iy_orig, ix_orig])
        epsf_model = calibs.get_epsf_model(rel, det, x_orig, y_orig)

        cx, cy = int(np.round(tx)), int(np.round(ty))
        x0, x1 = max(0, cx - win_half), min(nx, cx + win_half + 1)
        y0, y1 = max(0, cy - win_half), min(ny, cy + win_half + 1)
        wh, ww = y1 - y0, x1 - x0

        sub_img = (img - zodi)[y0:y1, x0:x1].copy()
        sub_var = var[y0:y1, x0:x1].copy()
        sub_flg = flags[y0:y1, x0:x1].copy()

        yy_w, xx_w = np.mgrid[0:wh, 0:ww]
        core_mask = ((xx_w - (tx - x0)) ** 2 + (yy_w - (ty - y0)) ** 2) <= (2.5**2)
        if np.any((sub_flg[core_mask] & BAD_PIXEL_FLAGS) != 0):
            continue

        ignore = (sub_flg & IGNORE_PIXEL_FLAGS) != 0
        bad_w = ignore | (~np.isfinite(sub_img)) | (~np.isfinite(sub_var)) | (sub_var <= 0)
        if np.mean(bad_w[core_mask]) > 0.3:
            continue
        w = np.where(bad_w, 0.0, 1.0 / np.where(sub_var > 0, sub_var, 1.0))

        # Subtract photospheric star flux at Gaia position if residual-excess centroiding is requested
        conv = ARCSEC2_TO_UFLUX_PER_MJYSR * omega_arcsec2
        if subtract_flux_uJy_fn is not None:
            f_star_mjysr = float(subtract_flux_uJy_fn(lam_um)) / conv
            p_star, xll_s, yll_s = render_epsf_stamp_centered(epsf_model, tx - x0, ty - y0, stamp_size=11, unit_flux=True)
            sub_img = sub_img - f_star_mjysr * _place_stamp_in_window(p_star, xll_s, yll_s, wh, ww)

        # Build neighbor basis columns (projected out per exposure)
        neigh_cols = []
        for n_ra, n_dec in neigh_coords:
            nxp, nyp = wcs.world_to_pixel_values(n_ra, n_dec)
            nxp, nyp = float(nxp), float(nyp)
            if (-2.0 <= nxp - x0 <= ww + 1.0) and (-2.0 <= nyp - y0 <= wh + 1.0):
                p_n, xll_n, yll_n = render_epsf_stamp_centered(
                    epsf_model, nxp - x0, nyp - y0, stamp_size=11, unit_flux=True
                )
                placed = _place_stamp_in_window(p_n, xll_n, yll_n, wh, ww)
                if np.sum(placed * (w > 0)) > 1e-4:
                    neigh_cols.append(placed.ravel())

        patches.append(
            {
                "t_ra": t_ra,
                "t_dec": t_dec,
                "wcs": wcs,
                "x0": x0,
                "y0": y0,
                "wh": wh,
                "ww": ww,
                "d": np.where(bad_w, 0.0, sub_img).ravel(),
                "w": w.ravel(),
                "conv": conv,
                "epsf": epsf_model,
                "neigh_cols": neigh_cols,
            }
        )

    if len(patches) < 5:
        return {"n_exp": len(patches), "ok": False}

    # Pre-project out sky (+ neighbors) weighted residuals for each patch, and evaluate joint chi2(dRA, dDec)
    # Using fixed mean flux amplitude f_uJy fitted jointly across all exposures in the band.
    chi2_map = np.zeros((len(ddec_grid), len(dra_grid)), dtype=np.float64)
    flux_map = np.zeros_like(chi2_map)
    ferr_map = np.zeros_like(chi2_map)

    # First compute baseline null chi2 (f=0)
    null_chi2 = 0.0
    patch_proj = []
    for p in patches:
        B_cols = p["neigh_cols"] + [np.ones(p["wh"] * p["ww"], dtype=np.float64)]
        B = np.column_stack(B_cols)
        w = p["w"]
        Bw = B * w[:, None]
        BTWB = B.T @ Bw
        try:
            BTWB_inv = np.linalg.inv(BTWB)
        except np.linalg.LinAlgError:
            BTWB_inv = np.linalg.pinv(BTWB)
        d = p["d"]
        d_perp = d - B @ (BTWB_inv @ (Bw.T @ d))
        null_chi2 += float(np.sum(w * d_perp * d_perp))
        patch_proj.append((p, B, Bw, BTWB_inv, d_perp))

    for iy, ddec in enumerate(ddec_grid):
        for ix, dra in enumerate(dra_grid):
            num = 0.0
            den = 0.0
            for p, B, Bw, BTWB_inv, d_perp in patch_proj:
                ra_q = p["t_ra"] + (dra / 3600.0) / cos_dec
                dec_q = p["t_dec"] + (ddec / 3600.0)
                qx, qy = p["wcs"].world_to_pixel_values(ra_q, dec_q)
                stamp, xll, yll = render_epsf_stamp_centered(
                    p["epsf"], float(qx) - p["x0"], float(qy) - p["y0"], stamp_size=11, unit_flux=True
                )
                # Template per 1 uJy of source flux:
                t_vec = _place_stamp_in_window(stamp, xll, yll, p["wh"], p["ww"]).ravel() / p["conv"]
                t_perp = t_vec - B @ (BTWB_inv @ (Bw.T @ t_vec))
                w = p["w"]
                num += float(np.sum(w * t_perp * d_perp))
                den += float(np.sum(w * t_perp * t_perp))
            if den > 0:
                f_hat = num / den
                dchi2 = (num * num) / den
                chi2_map[iy, ix] = null_chi2 - dchi2
                flux_map[iy, ix] = f_hat
                ferr_map[iy, ix] = 1.0 / np.sqrt(den)
            else:
                chi2_map[iy, ix] = null_chi2

    best_idx = np.unravel_index(np.argmin(chi2_map), chi2_map.shape)
    best_chi2 = float(chi2_map[best_idx])
    chi2_at_zero = float(
        chi2_map[int(np.argmin(np.abs(ddec_grid))), int(np.argmin(np.abs(dra_grid)))]
    )
    best_dra = float(dra_grid[best_idx[1]])
    best_ddec = float(ddec_grid[best_idx[0]])
    best_flux = float(flux_map[best_idx])
    best_ferr = float(ferr_map[best_idx])

    # 1-sigma contour extent in dRA, dDec (Delta chi2 <= 2.30 for 2 DOF, or <= 1.0 marginalized 1D)
    dchi2_1d = chi2_map - best_chi2
    in_1sig = dchi2_1d <= 2.30
    sig_ra = 0.5 * (dra_grid[np.any(in_1sig, axis=0)].max() - dra_grid[np.any(in_1sig, axis=0)].min()) if np.any(in_1sig) else np.nan
    sig_dec = 0.5 * (ddec_grid[np.any(in_1sig, axis=1)].max() - ddec_grid[np.any(in_1sig, axis=1)].min()) if np.any(in_1sig) else np.nan

    return {
        "ok": True,
        "n_exp": len(patches),
        "best_dra_arcsec": best_dra,
        "best_ddec_arcsec": best_ddec,
        "best_offset_arcsec": float(np.hypot(best_dra, best_ddec)),
        "sig_ra_arcsec": float(sig_ra),
        "sig_dec_arcsec": float(sig_dec),
        "best_flux_uJy": best_flux,
        "best_ferr_uJy": best_ferr,
        "snr_peak": float(best_flux / best_ferr) if best_ferr > 0 else np.nan,
        "flux_at_zero_uJy": float(flux_map[int(np.argmin(np.abs(ddec_grid))), int(np.argmin(np.abs(dra_grid)))]),
        "ferr_at_zero_uJy": float(ferr_map[int(np.argmin(np.abs(ddec_grid))), int(np.argmin(np.abs(dra_grid)))]),
        "delta_chi2_zero_vs_best": float(chi2_at_zero - best_chi2),
        "delta_chi2_best_vs_null": float(null_chi2 - best_chi2),
        "dra_grid": dra_grid,
        "ddec_grid": ddec_grid,
        "chi2_map": chi2_map,
    }
