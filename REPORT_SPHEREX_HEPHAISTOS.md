# Project Hephaistos: what SPHEREx can and cannot locate

## Result

The 0.75–5.0 µm data show short-wavelength evidence of contamination for **A, B, D, E and G**, with different strengths. For A and G the displacement exceeds all ten controls only before the astrometric floor is applied. A is a chromatic displacement, not an identified radio counterpart. D and E have independent JWST identifications. **C** is a short-wavelength photosphere; its mid-infrared attribution comes from the VMC source and WISE displacement, not a SPHEREx detection of the contaminant. **F, H, I and J** are consistent with M-dwarf photospheres below 5 µm; the origins of their 12–22 µm W3/W4 fluxes remain unresolved. A source at the projected stellar position in a broad beam is not necessarily circumstellar.

SPHEREx tests hot or warm material, stars and AGN only to the extent that they emit measurable flux below 5 µm. It does not exclude the 100–275 K blackbodies fitted to A–G by Suazo et al. (2024) or the 99–130 K blackbodies fitted to H–J in Paper III. For a blackbody, Fν(5 µm)/Fν(16 µm) is about 0.00055 at 180 K. Normalizing a 137 K blackbody to F's 3.34 mJy at 22 µm gives 0.008 µJy at 4.7 µm and 0.025 µJy at 5.0 µm, of order 0.02 µJy. These monochromatic illustrations are not bandpass fits or upper limits.

## Sample and spectra

Spectral band intervals in µm are D1 [0.75, 1.12), D23 [1.12, 2.42), D4 [2.42, 3.82), D6 [4.42, 5.02), D56 [3.82, 5.02), and D46 [2.42, 5.02). No binned spectrum channel sits on a band boundary, so closed and half-open endpoint comparisons give identical selections.

Table 1. Gaia DR4 positions at J2017.5, inverse-parallax distances, and AllWISE **beam** photometry. Parentheses give catalog S/N.

| ID | Gaia source | RA, Dec (deg) | pc | G / BP-RP | RUWE | variability | W3 mJy | W4 mJy |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| A | 3496509309189181184 | 191.303921, -26.867614 | 146.3 | 16.02 / 2.80 | 1.007 | VARIABLE | 3.10 (22.5) | 15.77 (16.6) |
| B | 4843191593270342656 | 59.015879, -40.530159 | 213.3 | 17.75 / 2.58 | 1.042 | POSSIBLE | 1.11 (13.9) | 2.04 (3.8) |
| C | 4649396037451459712 | 74.012752, -74.170607 | 218.6 | 18.42 / 3.03 | 0.968 | NON_VARIABLE | 0.99 (10.5) | 3.46 (5.0) |
| D | 2660349163149053824 | 351.963716, +5.107253 | 220.1 | 17.69 / 2.53 | 0.973 | NON_VARIABLE | 1.72 (10.4) | 6.22 (4.8) |
| E | 3190232820489766656 | 60.532502, -10.911300 | 275.8 | 17.03 / 2.22 | 1.029 | NON_VARIABLE | 1.39 (10.3) | 3.67 (3.6) |
| F | 2956570141274256512 | 78.443807, -25.186534 | 270.8 | 16.36 / 2.35 | 1.025 | VARIABLE | 0.64 (5.7) | 3.34 (4.5) |
| G | 2644370304260053376 | 353.885140, -0.073633 | 260.5 | 16.50 / 2.29 | 1.022 | VARIABLE | 0.79 (5.0) | 4.10 (3.5) |
| H | 2437221214075471744 | 354.011096, -9.333449 | 287.5 | 17.34 / 2.42 | 1.000 | NON_VARIABLE | 0.43 (2.4) | 3.34 (3.3) |
| I | 3854090071297359616 | 144.976331, +7.007735 | 170.5 | 17.44 / 2.79 | 0.977 | VARIABLE | 0.38 (2.4) | 3.36 (3.3) |
| J | 651765552072217216 | 128.069076, +14.705142 | 300.6 | 16.16 / 2.24 | 1.062 | VARIABLE | 0.53 (2.2) | 4.10 (2.8) |

Table 2. Stellar fits to λ ≤ 2.40 µm. Band residuals are in µJy with total-error S/N in parentheses. The debris control is outside the fitted M-star grid.

| ID | Av=0: K / χ²r | D4 zero | D6 zero | Av free: K / mag / χ²r | D4 fit | D6 fit | empirical D4 / D6 S/N |
| --- | --- | --- | --- | --- | --- | --- | --- |
| A | 3200 / 2.17 | +226.3 (+1.5) | +116.5 (+1.3) | 3400 / 0.50 / 1.26 | -46.7 (-0.3) | +33.1 (+0.4) | -0.9 / -0.1 |
| B | 3400 / 1.13 | +26.0 (+1.1) | +187.3 (+8.9) | 3400 / 0.00 / 1.15 | +26.0 (+1.1) | +187.3 (+8.9) | +0.4 / +6.1 |
| C | 3200 / 2.12 | +12.1 (+0.7) | +27.7 (+1.8) | 3200 / 0.00 / 2.16 | +12.1 (+0.7) | +27.7 (+1.8) | +1.0 / +2.0 |
| D | 3400 / 1.65 | +140.4 (+5.5) | +138.9 (+6.4) | 3400 / 0.00 / 1.68 | +140.4 (+5.5) | +138.9 (+6.4) | +5.4 / +4.2 |
| E | 3600 / 1.76 | +133.7 (+3.5) | +149.2 (+5.4) | 3600 / 0.00 / 1.79 | +133.7 (+3.5) | +149.2 (+5.4) | +2.3 / +1.6 |
| F | 3500 / 1.24 | +91.6 (+1.3) | +8.5 (+0.2) | 3700 / 0.25 / 0.95 | +45.0 (+0.6) | +65.8 (+1.5) | -0.9 / -1.6 |
| G | 3600 / 0.98 | +139.0 (+2.3) | +128.2 (+3.4) | 3600 / 0.00 / 1.00 | +139.0 (+2.3) | +128.2 (+3.4) | +0.5 / -0.2 |
| H | 3500 / 1.03 | -1.0 (-0.0) | -1.5 (-0.1) | 3500 / 0.00 / 1.05 | -1.0 (-0.0) | -1.5 (-0.1) | -1.1 / -1.0 |
| I | 3200 / 1.19 | +16.4 (+0.4) | +59.9 (+1.8) | 3200 / 0.00 / 1.21 | +16.4 (+0.4) | +59.9 (+1.8) | +0.7 / +1.9 |
| J | 3500 / 1.99 | +102.5 (+1.2) | -84.4 (-1.6) | 3700 / 0.25 / 0.88 | +35.7 (+0.4) | -19.8 (-0.4) | -1.3 / -2.7 |
| NegCtrl_01 | 3400 / 1.17 | +13.2 (+0.5) | +13.3 (+0.6) | 3400 / 0.00 / 1.20 | +13.2 (+0.5) | +13.3 (+0.6) | -0.7 / -0.1 |
| NegCtrl_02 | 3300 / 1.72 | +11.8 (+0.4) | +24.7 (+1.0) | 3300 / 0.00 / 1.76 | +11.8 (+0.4) | +24.7 (+1.0) | +0.3 / +1.0 |
| NegCtrl_03 | 3300 / 1.28 | -21.3 (-0.8) | -11.3 (-0.5) | 3300 / 0.00 / 1.31 | -21.3 (-0.8) | -11.3 (-0.5) | -1.4 / -0.2 |
| NegCtrl_04 | 3300 / 1.30 | +107.3 (+1.9) | +16.7 (+0.4) | 3400 / 0.25 / 1.15 | +36.7 (+0.6) | -6.2 (-0.2) | -0.2 / -0.5 |
| NegCtrl_05 | 3400 / 0.89 | +20.4 (+0.7) | +30.7 (+1.3) | 3400 / 0.00 / 0.91 | +20.4 (+0.7) | +30.7 (+1.3) | -0.0 / +0.6 |
| NegCtrl_06 | 3200 / 1.50 | +33.4 (+1.3) | +3.9 (+0.2) | 3300 / 0.25 / 1.31 | +17.4 (+0.7) | +0.7 (+0.0) | +0.3 / +0.1 |
| NegCtrl_07 | 3300 / 1.52 | +10.6 (+0.4) | +26.9 (+1.3) | 3300 / 0.00 / 1.56 | +10.6 (+0.4) | +26.9 (+1.3) | +0.0 / +1.1 |
| NegCtrl_08 | 3300 / 1.15 | +24.7 (+1.4) | +50.5 (+2.7) | 3300 / 0.00 / 1.17 | +24.7 (+1.4) | +50.5 (+2.7) | +0.6 / +1.9 |
| NegCtrl_09 | 3500 / 0.97 | +104.8 (+1.6) | +80.4 (+2.0) | 3500 / 0.00 / 0.99 | +104.8 (+1.6) | +80.4 (+2.0) | +0.8 / +0.1 |
| NegCtrl_10 | 3400 / 1.21 | +86.8 (+1.2) | -5.3 (-0.1) | 3500 / 0.25 / 0.91 | +1.4 (+0.0) | -22.0 (-0.5) | -0.6 / -1.5 |
| PosCtrl_Debris_CH | 5000 / 5.41 | +954.0 (+2.9) | +6232.4 (+42.6) | 4200 / 0.00 / 43.77 | -689.9 (-1.9) | +5401.3 (+31.6) | -2.5 / +10.5 |

Av of 0.25–0.50 mag for nearby stars at roughly 146–300 pc is not independent evidence of extinction. Temperature, M-dwarf atmosphere mismatch and calibration can trade off against reddening. For A, χ²r falls from 2.17 to 1.26. The empirical spectrum stacks 3300–3400 K controls (01, 02, 03, 05, 10; leave one out when testing a member). It inherits the fitted BT-Settl Av in `compare_empirical`. Mismatch matters for 3600–3700 K stars and especially the G-type debris control. [SED figure](fig1_hephaistos_spherex_seds.png).

<img src="fig1_hephaistos_spherex_seds.png" alt="SPHEREx stellar spectra and their separation in wavelength from WISE W3 and W4">

## Astrometry and empirical calibration

Table 3. Offsets are east, north in arcseconds relative to the propagated Gaia star. D4−D23 and D56−D23 distances are in mas. D56 reports the statistical score followed by the score with a 50 mas floor added in quadrature to each differential coordinate error. The residual peak S/N is signed; position and 06b scores are square roots of fit improvements, not calibrated one-dimensional Gaussian significances. In 06b the star is fixed at D23; the reported separation is from D23, not from the listed coordinate origin. Explicitly named boundary bands are **not localizations**; no half-grid positional error is assigned.

| ID | D4−23 (stat) | D56−23 (stat / floor) | D46 RA, Dec | D46 pos / peak | 06b RA, Dec; sep (score) | PAH µm (score) | boundary bands |
| --- | --- | --- | --- | --- | --- | --- | --- |
| A | 42.0 (5.4) | 108.4 (6.9 / 2.07) | 1.12, 1.06 | 7.6 / 18.3 | 0.90, 0.90; 1.29 (9.8) | 4.540 (2.1) | none |
| B | 24.4 (0.9) | 514.0 (8.3 / 6.45) | 1.93, -0.48 | 5.3 / 10.3 | 1.35, 0.00; 1.33 (4.7) | 3.323 (1.7) | none |
| C | 55.8 (2.3) | 17.7 (0.3 / 0.24) | -5.00, -5.00 | 0.0 / -11.2 | -4.50, -4.50; 6.35 (0.0) | 4.721 (1.6) | D46_resid, D56_resid, 06b |
| D | 84.1 (3.2) | 28.8 (0.4 / 0.35) | 0.78, 0.47 | 5.8 / 23.6 | 0.90, 0.90; 1.20 (2.5) | 4.162 (4.6) | none |
| E | 82.4 (4.2) | 68.4 (1.3 / 0.95) | -0.77, 1.12 | 8.0 / 21.3 | -0.90, 0.45; 0.96 (4.2) | 4.655 (2.5) | none |
| F | 22.4 (2.0) | 15.7 (0.6 / 0.28) | 1.81, 5.00 | 16.6 / 21.1 | 1.80, 4.50; 4.81 (12.7) | 4.474 (1.3) | D46_resid, D56_resid, 06b |
| G | 53.3 (3.3) | 218.8 (5.4 / 3.40) | 1.69, -0.10 | 6.1 / 17.3 | 4.50, 0.00; 4.51 (7.4) | 3.767 (1.3) | D56_resid, 06b |
| H | 106.3 (3.9) | 48.1 (0.7 / 0.56) | 0.10, 5.00 | 1.1 / 1.1 | 0.00, 1.35; 1.38 (4.0) | 3.290 (1.2) | D46_resid, D56_resid |
| I | 36.9 (1.3) | 37.6 (0.7 / 0.53) | 4.44, 5.00 | 9.8 / 9.9 | 4.50, 4.50; 6.32 (8.4) | 4.622 (3.1) | D46_resid, D56_resid, 06b |
| J | 49.1 (3.9) | 43.8 (1.4 / 0.75) | -5.00, 5.00 | 7.5 / 8.4 | -4.50, 4.50; 6.41 (7.4) | 4.919 (2.1) | D46_resid, D56_resid, 06b |
| NegCtrl_01 | 72.8 (3.2) | 131.0 (2.3 / 1.71) | 0.06, -5.00 | 2.6 / 2.7 | 0.45, -0.90; 1.02 (4.2) | 4.705 (2.4) | D46_resid |
| NegCtrl_02 | 88.5 (4.2) | 24.7 (0.5 / 0.33) | -2.75, -5.00 | 4.4 / 4.6 | -0.45, -1.80; 1.84 (4.0) | 4.639 (2.9) | D46_resid, D56_resid |
| NegCtrl_03 | 77.3 (2.7) | 92.2 (1.6 / 1.22) | -5.00, -5.00 | 0.0 / -19.2 | -0.45, 0.90; 0.99 (1.2) | 3.422 (2.3) | D46_resid, D56_resid |
| NegCtrl_04 | 131.5 (8.9) | 63.1 (2.4 / 1.12) | 0.75, -5.00 | 19.5 / 22.3 | 0.90, -4.50; 4.59 (17.8) | 4.919 (1.0) | D46_resid, D56_resid, 06b |
| NegCtrl_05 | 58.9 (2.4) | 60.4 (1.1 / 0.82) | 0.42, -1.61 | 1.3 / 1.9 | 0.45, -0.90; 1.00 (1.6) | 4.787 (2.0) | none |
| NegCtrl_06 | 34.3 (1.5) | 166.6 (2.6 / 2.06) | -0.70, 0.22 | 1.6 / 6.5 | -0.90, 0.45; 1.01 (1.8) | 4.458 (1.8) | D56_resid |
| NegCtrl_07 | 124.3 (5.4) | 283.0 (4.5 / 3.53) | -4.39, -5.00 | 13.8 / 13.8 | -3.60, -4.50; 5.74 (12.9) | 4.507 (1.7) | D46_resid, D56_resid, 06b |
| NegCtrl_08 | 110.2 (3.4) | 131.6 (1.6 / 1.36) | -5.00, 1.94 | 4.7 / 6.7 | -4.50, 1.80; 4.87 (5.0) | 4.622 (1.8) | D46_resid, D56_resid, 06b |
| NegCtrl_09 | 26.6 (2.3) | 119.2 (4.0 / 2.05) | 0.37, -3.01 | 12.6 / 19.8 | 4.50, -4.50; 6.30 (7.4) | 3.306 (1.3) | 06b |
| NegCtrl_10 | 12.3 (1.0) | 57.1 (2.0 / 0.99) | -0.03, -1.56 | 1.8 / 3.9 | 0.00, -1.35; 1.35 (1.8) | 4.409 (1.3) | D56_resid |
| PosCtrl_Debris_CH | 26.8 (4.9) | 41.1 (4.2 / 0.81) | -0.18, -0.06 | 8.5 / 162.2 | -0.45, -1.35; 1.44 (9.3) | 4.606 (3.2) | none |
| PosCtrl_PAH_W0735 | 114.5 (6.6) | 158.8 (5.5 / 2.74) | n/a, n/a | n/a / n/a | n/a, n/a; n/a (n/a) | 3.412 (21.7) | none |
| PosCtrl_PAH_IRAS16329 | n/a (n/a) | n/a (n/a / n/a) | n/a, n/a | n/a / n/a | n/a, n/a; n/a (n/a) | 3.399 (7.2) | D1, D23, D4, D56 |

Table 4. Full negative-control distributions, not a selection of quiet examples.

| score | 01 | 02 | 03 | 04 | 05 | 06 | 07 | 08 | 09 | 10 | range |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| res46_sig_pos | 2.6 | 4.4 | 0.0 | 19.5 | 1.3 | 1.6 | 13.8 | 4.7 | 12.6 | 1.8 | 0.0 to 19.5 |
| res46_pk_snr | 2.7 | 4.6 | -19.2 | 22.3 | 1.9 | 6.5 | 13.8 | 6.7 | 19.8 | 3.9 | -19.2 to 22.3 |
| d4_23_sig | 3.2 | 4.2 | 2.7 | 8.9 | 2.4 | 1.5 | 5.4 | 3.4 | 2.3 | 1.0 | 1.0 to 8.9 |
| d56_23_sig | 2.3 | 0.5 | 1.6 | 2.4 | 1.1 | 2.6 | 4.5 | 1.6 | 4.0 | 2.0 | 0.5 to 4.5 |
| df2_sig | 4.2 | 4.0 | 1.2 | 17.8 | 1.6 | 1.8 | 12.9 | 5.0 | 7.4 | 1.8 | 1.2 to 17.8 |
| pah_sig | 2.4 | 2.9 | 2.3 | 1.0 | 2.0 | 1.8 | 1.7 | 1.8 | 1.3 | 1.3 | 1.0 to 2.9 |
| d4_sig | 0.5 | 0.4 | -0.8 | 1.9 | 0.7 | 1.3 | 0.4 | 1.4 | 1.6 | 1.2 | -0.8 to 1.9 |
| d6_sig | 0.6 | 1.0 | -0.5 | 0.4 | 1.3 | 0.2 | 1.3 | 2.7 | 2.0 | -0.1 | -0.5 to 2.7 |
| av_d4_sig | 0.5 | 0.4 | -0.8 | 0.6 | 0.7 | 0.7 | 0.4 | 1.4 | 1.6 | 0.0 | -0.8 to 1.6 |
| av_d6_sig | 0.6 | 1.0 | -0.5 | -0.2 | 1.3 | 0.0 | 1.3 | 2.7 | 2.0 | -0.5 | -0.5 to 2.7 |
| emp_d4_sig | -0.7 | 0.3 | -1.4 | -0.2 | -0.0 | 0.3 | 0.0 | 0.6 | 0.8 | -0.6 | -1.4 to 0.8 |
| emp_d6_sig | -0.1 | 1.0 | -0.2 | -0.5 | 0.6 | 0.1 | 1.1 | 1.9 | 0.1 | -1.5 | -1.5 to 1.9 |

The master CSV gives upper-tail empirical ranks, (1 + number of controls at or above the tabulated score)/(1 + number compared), excluding the test object itself. These small-sample ranks are descriptive, not population false-alarm probabilities. The positive-only 06b scan searches roughly 400 correlated positions; the residual and PAH wavelength scans also select their maxima. Even for a regular two-coordinate fit, √Δχ² with two degrees of freedom is not a one-dimensional Gaussian z-score. A flat positive-only surface can select an arbitrary corner and return a negative signed peak.

The 41.1, 63.1 and 57.1 mas D56−D23 displacements of the bright debris, 04 and 10 controls motivate a sensitivity range of 45–60 mas, not a precisely measured universal noise model. Individual 45, 50 and 60 mas results are archived. [Controls and offsets](fig2_controls_and_offsets.png).

<img src="fig2_controls_and_offsets.png" alt="Astrometric and spectral diagnostic scores for all candidates and controls">

## Attribution by target

An instructive counterexample is control 04: its boundary-clipped 06b score is 17.8, compared with 12.7 for F and 8.4 for I. Both target maxima also reach the scan boundary. The formal scores alone cannot identify their emitters.

**A.** The 108.4 mas displacement has statistical score 6.9; with 45, 50 and 60 mas floors the scores are 2.28, 2.07 and 1.75. The blind residual is (+1.12, +1.06) arcsec. Propagating DR4 pmDec = −88.89 mas/yr removes the apparent radio coincidence. Ren et al. report 1.24–1.75 mJy at 1.18–3.26 arcsec, weighted mean 1.27 ± 0.34 arcsec. CASDA low2 instead gives 1.86 mJy at 0.51 arcsec from the **J2017.5** star. Different beams and CASDA positional uncertainties (making the 1.55–2.08 arcsec residual separations about 1.6σ for low2, 3.7σ for mid and 1.8σ for high in per-coordinate CASDA units) preclude identifying the NE residual with a specific radio centroid.

| A survey | SBID | scan midpoint UTC | offset at scan | offset at J2025.95 | CASDA σ_RA, σ_Dec (arcsec) | distance to residual at J2025.95 |
| --- | --- | --- | --- | --- | --- | --- |
| low2 | 38954 | 2022-04-05T16:31:33.000 | -0.448, +0.620 | -0.426, +0.948 | 0.96, 0.64 | 1.546 |
| mid | 21564 | 2021-01-18T21:35:41.000 | -0.996, +0.611 | -0.967, +1.046 | 0.57, 0.57 | 2.083 |
| high | 36148 | 2022-01-19T21:54:10.000 | +1.126, -1.133 | +1.149, -0.786 | 0.73, 1.01 | 1.843 |

**B.** The red continuum and eastward chromatic shift support contamination. Across D6 the per-bin residuals span +1.14 to +3.83 in S/N. Ren et al. give 2.01–2.90 mJy; 3.94 mJy is the distinct CASDA low2 measurement. A forced fit at the radio position is not a blind identification.

**C.** Ren et al. identify a VMC source about 3.5 arcsec north, toward the W3 displacement. The sub-5 µm photospheric spectrum does not independently identify it. Negative forced flux at the VMC prior is a subtraction diagnostic, not a negative luminosity.

**D and E.** The one-dimensional excess, D46 residual map and 06b scan are unseeded. The forced companion spectra are **not blind**: D uses the MIRI galaxy and E uses Ren et al.'s W3 centroid (`E_W3_sb`). Ren et al. already measured W3 displacements of 1.31 arcsec ENE (D) and 1.15 arcsec NW (E). Zackrisson et al. obtained 4.9–24 µm spectroscopy plus F560W, F1000W and F1500W imaging. D's MIRI star–galaxy separation at J2025.6 is about 1.12–1.15 arcsec at PA 36 degrees; the published F560W deblending already gives about 116 µJy for the galaxy. E's F560W stellar position is (60.5325741, −10.9112376) deg; their Fig. 1 explicitly does **not** give a reliable single centroid for the clumpy galaxy. A bright clump overlaps the star. The galaxies have z ≈ 0.92 and 0.4104, respectively.

D and E have D56−D23 statistical scores 0.4 and 1.3. D4−D23 gives 3.2 and 4.2, and 06b gives 2.5 and 4.2, all within the negative-control envelopes. E's PAH peak at 4.655 µm (2.5) is weaker than control 02 at 4.639 µm (2.9); it is not a blind PAH or redshift detection. Only two targets exceed the negative-control PAH-scan maximum of 2.9: D peaks at 4.162 µm (score 4.6 across bins spanning 4.09–4.24 µm; at z = 0.922 this corresponds to rest-frame 2.165 µm near Brγ rather than 3.3 µm PAH), and I peaks at 4.622 µm (score 3.1, driven by a single two-exposure bin of +519 µJy at 4.615 µm rather than a multi-bin feature).

**F.** Ren et al. had already identified VHS J051346.73−251104.1 (LS 10995315274417954). The three previously proposed eastern priors are LS 10995315274417954 (8.13 arcsec NE), CatWISE J051346.94−251119.2 (9.72 arcsec SE) and LS 10995315274417942 (7.17 arcsec SE); their eastward shifts cannot cancel. The long-wave Legacy assignment to LS 7954 is coupled to LS 7955 only 1.8 arcsec away (W3 approximately +1547 versus −471 µJy). Negative forced SPHEREx fluxes at LS 7918, 7997 and 7828 and the small observed chromatic displacement undermine an attribution based on signs of individual fitted coefficients. Forward ePSF injection of these three eastern forced companion fluxes into synthetic Star F frames ([injection test](catalogs/stage1/F_injection_test.csv)) predicts D56−D23 shifts of 104.7 mas (D56 injection, +103.3 mas east) to 178.5 mas (band-specific D23/D56 injection, +53.4 mas east), compared with the observed 15.7 mas. Ren et al.'s W3 centroid lies 0.70 ± 0.34 arcsec from the star (0.43 arcsec east, 0.55 arcsec north), consistent with the Atlas brightest pixel; a flux-weighted Atlas W3 centroid ([aperture moments](catalogs/stage1/F_w3_moments.csv)) is aperture dependent (+0.10, -0.08 and -0.21 arcsec east within 6, 8 and 10 arcsec). The direct WISE null experiment below fails; the W3/W4 excess is not localized.

**G.** Ren et al. (2025), not the classification table in Ren et al. (2026), confirmed the eastern VLBI AGN. The redward SPHEREx displacement is consistent with that identification. The signed EVN-prior fit need not give physical fluxes in the blue.

**H.** The roughly 2.6 arcsec W3 shift and a faint northeastern PSF-like object in Ren et al. warrant follow-up. The low-S/N WISE position and boundary-clipped SPHEREx residual do not isolate a 12–22 µm emitter.

**I.** LS 10995505503933934 is a PSF source with CatWISE W1−W2 ≈ 0.01 mag. Legacy assigns it −13.7 µJy in W3 (about −0.1 S/N), versus +383 µJy (2.8 S/N) at the star. Ren et al.'s W4 centroid is northwest (roughly −1.2, +3.0 arcsec), not toward that northeastern prior. Forced SPHEREx extraction on LS 10995505503933934 yields D46 = +54.4 ± 7.1 µJy (score +7.6), but a positive forced coefficient and a clipped residual do not identify a galaxy.

**J.** Ren et al.'s W3/W4 centroids point ESE/NNE, and their optical/NIR blend extends northeast. The `J_uncat_NW` prior (3.3 arcsec NW) is an ad hoc test position matching the corner-clipped D46 residual quadrant rather than Ren et al.'s blend, and does not establish the mid-infrared emitter. Use the Av-fit fluxes in Table 2 with the Av-fit temperature, not the Av=0 residuals.

## Atlas rotation experiment

An elliptical Gaussian was fitted to bright, isolated, unsaturated, stellar-color field sources on F's actual Atlas tile. Widths below are measured minor × major FWHM (arcsec). Each band uses its recorded mid-observation epoch and a field-star flux calibration. The test compares a star plus sky with the same model plus three companions. Raw RSS gains in image units are not independent-pixel Δχ². We repeat the entire constrained fit at three rotations and nonoverlapping blank positions. The latter retain Atlas pixel correlations; the empirical tail fraction is (1 + exceedances)/(1 + placements). Rotating the pattern tests residuals of the bright star as well as sky noise. Gaussian PSF mismatch, blends and the small W4 calibrator sample limit flux accuracy.

| band | stars | FWHM | pixels/beam | non-negative-constrained RSS gains: 0°, 90°, 180°, 270° | blanks | blank p | all signed fluxes positive |
| --- | --- | --- | --- | --- | --- | --- | --- |
| W1 | 40 | 8.53 × 9.33 | 47.7 | 39.9, 17.4, 4, 6.96 | 62 | 0.016 | True |
| W2 | 40 | 9.51 × 10.50 | 59.8 | 12.2, 5.81, 0.377, 1.95 | 80 | 0.012 | False |
| W3 | 40 | 12.98 × 13.68 | 106.4 | 6.66, 0.421, 21, 12.2 | 80 | 0.309 | False |
| W4 | 5 | 16.52 × 17.34 | 171.7 | 0.268, 0.29, 0.511, 0 | 80 | 0.210 | False |

[Every signed and constrained trial](catalogs/stage1/F_psf_trials.csv) and [calibrators](catalogs/stage1/F_psf_calibrators.csv). Neither W3 nor W4 beats all rotations or yields an all-positive signed decomposition. The W1/W2 evidence is not a substitute for a W3/W4 attribution.

## Forced spectra and controls

The per-exposure covariance is scaled up for poor reduced χ². Band errors include excess inter-bin scatter and a non-averaging 3% flux floor; neither removes covariance between close priors. Signed estimates are retained. Selected examples (µJy); [all bands and priors](catalogs/stage1/companion_bands.csv) (including alternate priors for B and G).

| target | prior | band | flux ± error | score |
| --- | --- | --- | --- | --- |
| B | RACS_high_J0356 | D46 | +34.4 ± 22.4 | +1.5 |
| C | VMC_J045603 | D23 | -42.0 ± 10.8 | -3.9 |
| D | JWST_D_gal | D46 | +90.8 ± 45.3 | +2.0 |
| E | E_W3_sb | D46 | +144.7 ± 33.7 | +4.3 |
| F | LS_10995315274417955_6.5as | D46 | -42.0 ± 20.0 | -2.1 |
| F | LS_10995315274417997_6.6as | D46 | -66.9 ± 9.4 | -7.1 |
| F | LS_10995315274417942_7.2as | D46 | +55.3 ± 16.9 | +3.3 |
| F | LS_10995315274417828_7.6as | D46 | -61.2 ± 12.6 | -4.9 |
| F | LS_10995315274417918_8.0as | D46 | -61.2 ± 16.1 | -3.8 |
| F | LS_10995315274417954_8.1as | D46 | +106.3 ± 16.5 | +6.4 |
| F | CatW_J051346p9_SE | D46 | +71.0 ± 10.9 | +6.5 |
| G | EVN_AGN_J2335 | D1 | -23.6 ± 45.9 | -0.5 |
| I | LS_10995505503933934_6.8as | D46 | +54.4 ± 7.1 | +7.6 |
| J | J_uncat_NW | D23 | -115.1 ± 26.3 | -4.4 |

B uses the high-band radio prior in the main solution, G the EVN prior. The separate RACS-mid (B) and nearly coincident Tractor (G) spectra are alternative fits, not additional components in that solution.

**IRAS 16329+8252 is not a validated PAH control.** The manifest and exposure WCS use the AllWISE galaxy (246.8368449, +82.7607835 deg), not the erroneous alternate downloader coordinates. Both channels clipping at (−5.5, +5.5) arcsec gives missing differential astrometry, not 0 mas. Enlarging the grid to ±20 arcsec gives D23 (-6.46, +6.46); omitting the 1.08 arcsec Gaia neighbor gives (-1.15, +0.07). The apparent displacement is highly prior-dependent. In the original spectrum the 3.369 µm bin has only two exposures, 1134 ± 142 µJy (statistical), next to −116 µJy at 3.292 µm. Do not interpret the associated scan peak as a recovery. [Expanded grids](catalogs/stage1/IRAS_expanded.csv) and [exposure diagnostics](catalogs/stage1/IRAS_exposures_all_priors.csv).

**Other controls.** W0735 provides a strong PAH comparison. The debris control is the Hα-emitting G-type extreme-debris candidate of Contardo & Hogg (DR4 Teff 5873 K), not an M dwarf. Its 4200 K Av fit hits the top of the M-star grid and has poor χ²r; the 5000 K Av=0 solution is a different model. Neither is a precision stellar temperature. The 52-row Gaia cross-match is from an FGK-selected study.

**NegCtrl_09.** The 0.312 arcsec REX component LS 10995318013306723 (with `fracflux_w2` = 4.30) is not at the 3.03 arcsec southern residual or the 06b corner (+4.5, −4.5). If real with a roughly flat W2-to-D6 Fν it would add about 300 µJy (W2 = 295 µJy), versus +80 ± 40 µJy measured. A Tractor deblending artifact near the G=16.45 star is plausible. Keep this object in the null distribution. [DR10 field](catalogs/stage1/NegCtrl_09_tractor_brick.csv).

## Archive evidence

Counts below are rows within the recorded search cone or intersecting footprints, not identifications. Zero entries in a catalog do not demonstrate image coverage or give a flux upper limit. An error is not a non-detection. W1/W2-only unWISE and reactivated NEOWISE are checks on blends, not independent W3/W4 epochs. AllWISE `p3am_cdd` is an Atlas coadd; the multiepoch source table is `allwise_p3as_mep`, distinct from `p1bs_psd` Level 1b single-frame detections. [Queries, endpoints, radii, times and status](catalogs/stage1/inventory.csv).

The [IRSA table inventory](catalogs/stage1/WISE_product_schema.csv) does not list an AllWISE single-frame TAP table named `p3al_ep`. The time series here use cryogenic Level 1b measurements and reactivation exposures, not Atlas coadds relabelled as individual frames.

| search | F | H | I | J |
| --- | --- | --- | --- | --- |
| 6df | 0 | 0 | 0 | 0 |
| akari_fis | 0 | 0 | 0 | 0 |
| akari_irc | 0 | 0 | 0 | 0 |
| allwise | 72 | 57 | 40 | 51 |
| allwise_mep | 33 | 46 | 22 | 16 |
| alma | 0 | 0 | 0 | 0 |
| atlas_rows | 4 | 4 | 4 | 4 |
| bright_halo | 1 | 0 | 0 | 3 |
| catwise | 7 | 7 | 6 | 4 |
| desi | 0 | 0 | 0 | 0 |
| erass1 | 0 | 0 | 0 | 0 |
| field | 29707 | not queried | not queried | not queried |
| first | 0 | 0 | 0 | 0 |
| gleam | 0 | 0 | 0 | 0 |
| glimpse_images | 0 | 0 | 0 | 0 |
| herschel | 0 | 0 | 0 | 0 |
| hsa_photo | 0 | 0 | 0 | 0 |
| hsa_spectra | 0 | 0 | 0 | 0 |
| iras | 0 | 0 | 0 | 0 |
| iras_cirrus | image | image | image | image |
| iras_fsc | 0 | 0 | 0 | 0 |
| iso_spectra | 0 | 0 | 0 | 0 |
| jwst | error | error | error | error |
| jwst_footprints | 0 | 0 | 0 | 0 |
| jwst_pointing | 0 | 0 | 0 | 0 |
| mast_local_overlap | error | error | error | error |
| mast_pointed_count | 0 | 0 | 0 | 0 |
| mast_position_count | 0 | 0 | 0 | 0 |
| msx | 0 | 0 | 0 | 0 |
| ned | 2 | 8 | 7 | 3 |
| neowise | 393 | 270 | 275 | 270 |
| neowise_gator | 393 | 270 | 275 | 270 |
| nsc | 12 | 13 | 7 | 10 |
| nsc_compact | not queried | not queried | not queried | 10 |
| nvss | 0 | 0 | 0 | 0 |
| pacs100 | 0 | 0 | 0 | 0 |
| pacs160 | 0 | 0 | 0 | 0 |
| pacs70 | 0 | 0 | 0 | 0 |
| planck_cirrus | image | image | image | image |
| racs_dr1 | 0 | 0 | 0 | 0 |
| racs_high | 0 | 0 | 0 | 0 |
| racs_low | error | error | error | error |
| racs_low2 | 0 | 0 | 0 | 0 |
| racs_mid | 0 | 0 | 0 | 0 |
| sdss | 0 | 0 | 0 | 0 |
| sdss_compact | not queried | not queried | not queried | 0 |
| seip | 0 | 0 | 0 | 0 |
| seip_images | 0 | 0 | 0 | 0 |
| servs_images | 0 | 0 | 0 | 0 |
| sha | error | error | error | error |
| simbad | 1 | 0 | 0 | 0 |
| spitzer | 0 | 0 | 0 | 0 |
| spitzer_aors | 0 | 0 | 0 | 0 |
| spitzer_irac | 0 | 0 | 0 | 0 |
| spitzer_irs | 0 | 0 | 0 | 0 |
| swire_images | 0 | 0 | 0 | 0 |
| tgss | 0 | 0 | 0 | 0 |
| tractor | 42 | 20 | 15 | 13 |
| tractor_compact | not queried | not queried | not queried | 13 |
| unwise | 5 | 4 | 4 | 4 |
| unwise_compact | not queried | not queried | not queried | 4 |
| unwise_irsa | 6 | 6 | 6 | 4 |
| unwise_w1 | image | image | image | image |
| unwise_w2 | image | image | image | image |
| unwise_w3 | image | image | image | image |
| unwise_w4 | image | image | image | image |
| vhs | 3 | 6 | 0 | 0 |
| viking | 0 | 0 | 0 | 0 |
| vlass | 0 | 0 | 0 | 0 |
| vmc | 0 | 0 | 0 | 0 |
| vmc_compact | not queried | not queried | not queried | 0 |
| wise_cryo | 20 | 12 | 11 | 27 |

The official [DR10 Tractor brick extracts](catalogs/stage1/tractor_brick_queries.csv) retain fitbits, fracflux, ivars and signed fluxes independently of the TAP service. The [epoch offsets](catalogs/stage1/A_epoch_offsets.csv) use CASDA catalog RA/Dec, not the optional declination correction. [Image checks](catalogs/stage1/image_checks.csv) list inspected frames and failure states. Point-source catalog matches, cirrus on arcminute scales and broad radio or far-infrared beams do not assign a WISE excess to an individual object.

Selected **signed** Legacy DR10 forced coefficients (µJy; formal S/N). In H a bright northern SER model is paired with a strongly negative nearby PSF model. In J a southeastern optical prior receives part of W3, but not a significant positive W4 flux. Neither gives a unique broadband counterpart. [All priors and CatWISE associations](catalogs/stage1/field_forced_photometry.csv).

| field | LS ID | type | sep (arcsec) | W3 | W4 |
| --- | --- | --- | --- | --- | --- |
| F | 10995315274417921 | PSF | 0.04 | +323.0 (+3.5) | +19648.0 (+11.3) |
| F | 10995315274417954 | SER | 8.13 | +1547.3 (+14.0) | -20540.9 (-10.8) |
| F | 10995315274417955 | PSF | 6.52 | -471.1 (-5.1) | +17759.3 (+10.2) |
| H | 10995408501213684 | PSF | 0.04 | +376.2 (+2.7) | +4963.5 (+2.1) |
| H | 10995408501213714 | PSF | 4.51 | +64.6 (+0.5) | +409.5 (+0.2) |
| H | 10995408501213689 | PSF | 9.49 | -1243.9 (-8.9) | -10269.8 (-4.3) |
| H | 10995408501213699 | SER | 10.42 | +1845.3 (+12.3) | +18278.6 (+7.5) |
| I | 10995505503933909 | PSF | 0.02 | +382.7 (+2.8) | +5409.7 (+2.2) |
| I | 10995505503933934 | PSF | 6.78 | -13.7 (-0.1) | +3717.5 (+1.5) |
| J | 10995551421076378 | PSF | 0.05 | +535.4 (+2.8) | +7516.1 (+2.6) |
| J | 10995551421076405 | EXP | 5.06 | +525.2 (+2.7) | -411.1 (-0.1) |

Brightest pixel inside 8 arcsec of the catalog J2017.5 position (east, north; arcsec). These comparisons use the original four-band images, not the unWISE W1/W2 source catalog. Peaks are pixelized and background-sensitive, not fitted component positions. [Optical grz FITS and RGB checks](catalogs/stage1/legacy_cutout_stats.csv).

| field | Atlas W3 | unWISE W3 | Atlas W4 | unWISE W4 |
| --- | --- | --- | --- | --- |
| F | +0.3, +0.7 | +0.3, +4.7 | +1.7, -0.7 | +3.1, -0.8 |
| H | +2.4, -1.1 | +2.4, +1.6 | +2.4, +0.2 | -0.4, +1.6 |
| I | +0.4, -2.9 | +0.4, -4.2 | -1.0, +2.6 | +0.4, -1.4 |
| J | +1.9, -1.7 | -2.1, -7.2 | +0.6, +5.1 | +0.6, +6.5 |

AllWISE/NEOWISE quality follow-up. Bright neighbors within 15 arcmin meet W1<8, W2<7, W3<4 or W4<1 mag; n/a means none in this cut. Single-frame counts require S/N ≥3, valid uncertainty, good frame quality and no band-specific contamination or moon mask. Visit medians are descriptive; they do not measure variability of a putative cold companion.

| ID | cc / moon | nb / na | nearest bright (arcsec) | cryo W3 / W4 good | NEO W2 good / all; visits | W2 median range (mag) | IRIS / Planck contrast (MAD) |
| --- | --- | --- | --- | --- | --- | --- | --- |
| F | 0000 / 0000 | 1 / 0 | 578 | 2 / 0 | 353 / 385; 21 | 12.668–12.768 | +0.98 / +1.37 |
| H | 0000 / 1100 | 1 / 0 | n/a | 0 / 0 | 237 / 269; 21 | 13.595–13.768 | +0.53 / +0.18 |
| I | 0000 / 0000 | 1 / 0 | n/a | 0 / 1 | 242 / 274; 21 | 13.202–13.349 | -0.14 / -0.08 |
| J | 0000 / 5744 | 1 / 0 | 424 | 0 / 0 | 242 / 270; 21 | 12.554–12.668 | +0.87 / +1.69 |

The [individual flags](catalogs/stage1/wise_target_flags.csv) include saturation, profile-fit quality and aperture flags. Negative SAA separations and moon-flag counts are retained in the [single-exposure audit](catalogs/stage1/single_epoch_quality.csv), not interpreted as astrophysical variability. No flagged diffraction spike or nearby bright-star halo can by itself explain or exclude a blend; the [cirrus contrasts](catalogs/stage1/cirrus_contrast.csv) compare the central region with a local annulus on one-degree maps, not at WISE resolution. Original four-band **unWISE coadds**, including W3/W4, reprocess much the same cryogenic exposures; the unWISE point-source catalog and post-cryogenic NEOWISE light curves are W1/W2 only. Image peak pixels in the archive are not precision centroids.

MAST returned zero JWST product centers in the 1.2 × 1.0 degree pointing boxes around F, H, I and J, whereas the same query recovers products around D. These are pointing searches, not a claim about all mosaic edges. The secondary ESA JWST footprint view also misses the known D observation and is not used to establish absence. The ALMA ObsCore footprint search returned no overlapping public entries in these four fields. Neither result supplies a flux upper limit. Spitzer results distinguish AOR pointings from high-level product footprints and SEIP source entries; failed legacy endpoints are not evidence of missing observations.

The independent MAST filtered positional search (10 arcsec, JWST collection) returns these observation-record counts: D: 27, F: 0, H: 0, I: 0, J: 0. D is a positive field check. A record count is not a count of independent telescope visits. The inventory contains 293 distinct target/service queries, 17 of which returned errors. Image downloads and official Tractor brick checks are tabulated separately.

The [retry history](catalogs/stage1/superseded_requests.jsonl) retains superseded requests from the supplemental MAST checks.

## Provenance

Gaia DSC joint class is `unclassified` for all ten; the UCA classifications are `STAR_M_*`. Astrometric and variability indicators describe the stars, not the location of the W3/W4 emission. The direct grids reach ±5.5 arcsec (coarse ±5 plus fine ±0.5); residual grids reach ±5.0 arcsec and 06b searches ±4.5 arcsec. A maximum at any fine-grid edge is censored even inside these outer bounds. Every affected band is listed in Table 3.

[Master measurements and empirical ranks](master_summary_table.csv), [06b scan results](centroids/dipole_free_d46_test.csv), [spectra](spectra/), [centroid summaries](centroids/), [negative-control sample](negative_controls.csv). Rebuild from the archived L2 cutouts with `04_pipeline_worker.py`, then `06b_dipole_free_offset_check.py`, `06c_field_diagnostics.py`, `08_compile_report_tables.py`, `07_make_figures.py` and `08b_write_stage1_report.py`. The tables and figures use the same measured quantities; rounding is for display.

Primary sources (archived locally): [Suazo et al. 2024, Paper II](literature/2405.02927/); [Paper III, secondary sample](literature/2607.25701/); [Ren et al. 2025, VLBI](literature/2501.05152/); [Ren et al. 2026, WISE and catalog astrometry](literature/2607.03619/); [Zackrisson et al. 2026, Paper IV](literature/2607.09460/); [Contardo & Hogg 2024](literature/2403.18941/).

For a serialized local rebuild run `sh stage1_run.sh`; add `--archives` to retry missing archive queries. Set `REFIT_RAW=1` to re-extract the single-source spectra rather than use the archived exposure photometry. See the [referee disposition index](catalogs/stage1/referee_dispositions.csv), `catalogs/stage1/verification.json` and `stage1_files.csv` for the checks and generated files.
