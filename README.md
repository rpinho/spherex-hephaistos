# Project Hephaistos: SPHEREx Spectrophotometry and Multi-Archive Vetting

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25075224.svg)](https://doi.org/10.5281/zenodo.25075224)

NASA SPHEREx DR1/QR3 (0.75-5.0 um) forced-ePSF spectrophotometry, sub-pixel chromatic astrometry, and 293 archival catalog/image queries vetting all 10 Project Hephaistos M-dwarf Dyson-sphere candidates (A-G primary sample; H-J secondary sample) against 10 Gaia DR4 M-dwarf negative controls and 3 positive controls.

See [REPORT_SPHEREX_HEPHAISTOS.md](REPORT_SPHEREX_HEPHAISTOS.md) for the complete analysis, tables, provenance, and caveats.

## Summary of Findings

- **Contaminated below 5 um (A, B, D, E, G):**
  - **Candidate B (`Gaia DR4 4843191593270342656`):** `+187.3 uJy` red continuum excess in D6 (4.42-5.02 um; `+8.9 sigma` total-error S/N vs 3400 K BT-Settl photosphere, `+6.1 sigma` vs empirical M-dwarf template) paired with an eastward chromatic centroid displacement `D56 - D23 = 514.0 mas` (`8.3 sigma` statistical, `6.45 sigma` with 50 mas astrometric floor), confirming contamination toward the background radio AGN (`RACS_high` 2.01 mJy, `RACS_mid` 2.22 mJy, `RACS_low2` 3.94 mJy).
  - **Candidate A (`Gaia DR4 3496509309189181184`):** chromatic displacement `D56 - D23 = 108.4 mas` (`6.9 sigma` statistical; `2.28`, `2.07`, and `1.75 sigma` under 45, 50, and 60 mas astrometric floors) with a blind D46 residual at `(+1.12, +1.06)"`. The shift exceeds all 10 negative controls only before the astrometric floor is applied. Propagating DR4 `pmDec = -88.89 mas/yr` to ASKAP scan midpoints and SPHEREx J2025.95 leaves 1.55-2.08 arcsec separation from CASDA RACS positions, precluding identifying the NE residual with a specific radio centroid.
  - **Candidates D (`Gaia DR4 2660349163149053824`) and E (`Gaia DR4 3190232820489766656`):** D4/D6 excesses (`D`: `+5.5 / +6.4 sigma`; `E`: `+3.5 / +5.4 sigma` BT-Settl, `+2.3 / +1.6 sigma` empirical) and blind D46 residuals match the background galaxies identified by JWST/MIRI (`z ~ 0.92` and `z = 0.4104`). `D` shows an unseeded 4.162 um feature (score `4.6`, near rest-frame Br-gamma at `z = 0.922`).
  - **Candidate G (`Gaia DR4 2644370304260053376`):** D6 excess `+128.2 uJy` (`+3.4 sigma` BT-Settl, `-0.2 sigma` empirical) and `D56 - D23 = 218.8 mas` (`5.4 sigma` statistical, `3.40 sigma` with 50 mas floor) eastward, consistent with the eastern VLBI AGN confirmed by Ren et al. (2025).
- **Photospheric below 5 um with external mid-IR prior (C):**
  - **Candidate C (`Gaia DR4 4649396037451459712`):** consistent with a 3200 K photosphere below 5 um (`D4 = +0.7 sigma`, `D6 = +1.8 sigma`, `D56 - D23 = 17.7 mas`). Its mid-IR attribution comes from the VMC source (~3.5" N) and WISE displacement rather than a SPHEREx detection.
- **Unresolved at 12-22 um (F, H, I, J):**
  - **Candidates F (`Gaia DR4 2956570141274256512`), H (`2437221214075471744`), I (`3854090071297359616`), and J (`651765552072217216`)** match M-dwarf photospheres below 5 um. SPHEREx (< 5 um) does not exclude 99-275 K blackbodies peaking at 12-22 um.
  - For **Candidate F**, three independent tests show the proposed eastern Legacy DR10 / CatWISE priors do not localize its 12-22 um excess:
    1. Forward ePSF injection of the three eastern forced SPHEREx companion fluxes into synthetic Star F frames predicts `D56 - D23 = 104.7` to `178.5 mas` (`+53.4` to `+103.3 mas` east), vs `15.7 mas` observed (`0.28 sigma` with 50 mas floor).
    2. Legacy DR10 Tractor's `+1547 uJy` W3 (`-20,541 uJy` W4) coefficient on `LS 10995315274417954` (8.13" NE) is coupled to `-471 uJy` W3 (`+17,759 uJy` W4) on `LS 10995315274417955` only 1.8" away, while Ren et al.'s W3 centroid sits `0.70 +/- 0.34"` from the star.
    3. An empirical elliptical-PSF Atlas rotation and 80-blank-sky control experiment fails in W3 (`p = 0.309`) and W4 (`p = 0.210`), with neither band beating all rotations or yielding an all-positive signed decomposition.
  - Across 293 archival queries (`catalogs/stage1/inventory.csv`; 276 succeeded, 17 returned service errors), MAST positional searches return 0 JWST records for F, H, I, and J (vs 27 for D), and ALMA, Spitzer, Herschel, AKARI, and radio archives leave their 12-22 um emitters unresolved.

![SPHEREx SEDs and WISE W3/W4 separation](fig1_hephaistos_spherex_seds.png)

![Diagnostic scores for candidates and controls](fig2_controls_and_offsets.png)

## Prior Art and Credit

This study builds directly on prior discoveries, archival identifications, and community checks:

- **Suazo et al. (2024)**, *Project Hephaistos - II. Dyson sphere candidates from Gaia DR3, 2MASS, and WISE* ([arXiv:2405.02927](https://arxiv.org/abs/2405.02927), MNRAS 531, 695): discovery and SED modeling of Candidates A-G.
- **Korn et al. (2026)**, *Project Hephaistos - III. Characterizing anomalous infrared sources identified as Dyson-sphere candidates* ([arXiv:2607.25701](https://arxiv.org/abs/2607.25701)): characterization and secondary sample H-J.
- **Ren, Garrett & Siemion (2024, 2025)** ([arXiv:2405.14921](https://arxiv.org/abs/2405.14921), [arXiv:2501.05152](https://arxiv.org/abs/2501.05152)) and **Ren et al. (2026)** ([arXiv:2607.03619](https://arxiv.org/abs/2607.03619)): VLBI AGN confirmation for Candidate G, background-source analysis, and WISE/VMC/catalog astrometry.
- **Zackrisson et al. (2026)**, *Project Hephaistos - IV. James Webb Space Telescope Observations of Two Dyson Sphere Candidates* (JWST Cycle 4 GO 7199, [arXiv:2607.09460](https://arxiv.org/abs/2607.09460)): JWST/MIRI imaging and MRS spectroscopy of Candidates D and E.
- **Contardo & Hogg (2024)** ([arXiv:2403.18941](https://arxiv.org/abs/2403.18941)): extreme-debris FGK positive control (`Gaia DR3 3004530769758177280`).
- **`@noemascope`**: inspired this analysis through their G-HAT SPHEREx spectroscopic check demonstrating how SPHEREx Level-2 spectrophotometry and null controls test WISE mid-infrared excess candidates.

## Repository Contents

- `REPORT_SPHEREX_HEPHAISTOS.md`: Full technical report generated directly from archived tables and summaries.
- `master_summary_table.csv`: Master measurements, model residuals, differential astrometry, and upper-tail empirical ranks for all 23 targets and controls.
- `negative_controls.csv`, `spherex_tap_schema.csv`, `stage1_files.csv`: Negative-control Gaia DR4/AllWISE catalog, SPHEREx TAP schema snapshot, and verification manifest.
- `01*.py` - `09_verify_stage1.py`, `stage1_run.sh`: End-to-end data retrieval, SPHEREx forced-ePSF and astrometric pipeline, archival audit, figure generation, report compiler, and fail-closed verification suite.
- `spectra/`: Extracted raw (`_raw.csv`), binned (`_binned.csv`), BT-Settl fitted (`_btfit.csv`), and companion-deblended SPHEREx spectra for all 23 targets/controls.
- `centroids/`: Per-target summary JSONs (`*_summary.json`) and 06b dipole-free scan results (`dipole_free_d46_test.csv`).
- `catalogs/` and `catalogs/stage1/`: Gaia DR3/DR4, AllWISE, CatWISE2020, 2MASS, Legacy DR10 Tractor, CASDA RACS, VizieR radio, MAST/ALMA/Spitzer/Herschel/AKARI query records, and `verification.json` (large raw Legacy Tractor brick FITS caches are excluded and re-fetched on demand by `05d_archive_images.py`).
- `calibs/bt_settl/`: Binned solar BT-Settl model grid CSVs (`1200-5000 K`, `log g = 5.0`) from SVO.
- `cutouts/*/manifest.csv`: Exact IRSA SPHEREx Level-2 cutout URI manifests for every exposure.

Raw SPHEREx Level-2 FITS cutouts, SPHEREx static FITS calibrations, WISE FITS cutouts, Legacy DR10 FITS bricks, and local arXiv PDFs/tarballs (~2 GB total) are omitted from git to keep the repository lightweight.

## Verification and Reproduction

Offline verification of the summary tables, figures, and report from the committed release artifacts (requires Python 3.10+, `numpy`, `pandas`, `scipy`, `astropy`, `photutils`, `matplotlib`, `requests`, `pillow`):

```bash
python3 08_compile_report_tables.py
python3 07_make_figures.py --check
python3 08b_write_stage1_report.py --check
```

To re-fetch raw SPHEREx cutouts, WISE tiles, Legacy DR10 Tractor bricks, and archive queries before running a full pixel-level rebuild:

```bash
sh stage1_run.sh --archives
```

## Citation

> Pinho, R. (2026). *Project Hephaistos: NASA SPHEREx 0.75-5.0 um Spectrophotometry and Multi-Archive Vetting* (v1.0.0). Zenodo. https://doi.org/10.5281/zenodo.25075224 (Concept DOI: https://doi.org/10.5281/zenodo.25075223)
