"""Render science tables from the archived measurements, not hand-copied rows."""
import json
import sys
from pathlib import Path
from importlib.machinery import SourceFileLoader

import numpy as np
import pandas as pd

ROOT=Path(__file__).resolve().parent
OUT=ROOT/'catalogs/stage1'
worker=SourceFileLoader('wk',str(ROOT/'04_pipeline_worker.py')).load_module()


def table(headers,rows):
    return '\n'.join('| '+' | '.join(str(val) for val in row)+' |' for row in [headers,['---']*len(headers),*rows])


def value(number,places=1):
    return f'{number:.{places}f}' if pd.notna(number) else 'n/a'


def companion_data():
    rows=[]
    for key in 'ABCDEFGHIJ':
        summary=json.loads((ROOT/f'centroids/{key}_summary.json').read_text())
        priors=[(label,'primary',prediction) for label,prediction in summary.get('companion_d46',{}).items()]
        alt=summary.get('alternate_prior')
        if alt: priors.append((alt,'alternate',None))
        for label,fit_role,prediction in priors:
            data=pd.read_csv(ROOT/f'spectra/{key}_comp_{label}_binned.csv')
            for band,low,high in [('D1',.75,1.12),('D23',1.12,2.42),('D4',2.42,3.82),('D56',3.82,5.02),('D46',2.42,5.02)]:
                sub=data[(data.lambda_um>=low)&(data.lambda_um<high)]; mean,err=worker.companion_mean(sub)
                if band=='D46' and prediction is not None: np.testing.assert_allclose([mean,err],prediction,rtol=1e-10)
                rows.append(dict(key=key,prior=label,fit_role=fit_role,band=band,n_bins=len(sub),flux_uJy=mean,error_uJy=err,score=mean/err))
    return pd.DataFrame(rows)


def report(master,comp):
    targets=master.query("kind=='hephaistos'"); negatives=master.query("kind=='neg_ctrl'"); rows=[]
    gaia=pd.read_csv(ROOT/'catalogs/hephaistos_gaia_dr4.csv',dtype={'source_id':str}); wise=pd.read_csv(ROOT/'catalogs/hephaistos_allwise.csv').set_index('target_label')
    for star in gaia.itertuples():
        aw=wise.loc[star.label]; rows.append([star.label,star.source_id,f'{star.ra:.6f}, {star.dec:+.6f}',f'{1000/star.parallax:.1f}',f'{star.phot_g_mean_mag:.2f} / {star.bp_rp:.2f}',f'{star.ruwe:.3f}',star.phot_variable_flag,f'{31.674e3*10**(-.4*aw.w3mpro):.2f} ({aw.w3snr:.1f})',f'{8.363e3*10**(-.4*aw.w4mpro):.2f} ({aw.w4snr:.1f})'])
    parts=['''# Project Hephaistos: what SPHEREx can and cannot locate

## Result

The 0.75–5.0 µm data show short-wavelength evidence of contamination for **A, B, D, E and G**, with different strengths. For A and G the displacement exceeds all ten controls only before the astrometric floor is applied. A is a chromatic displacement, not an identified radio counterpart. D and E have independent JWST identifications. **C** is a short-wavelength photosphere; its mid-infrared attribution comes from the VMC source and WISE displacement, not a SPHEREx detection of the contaminant. **F, H, I and J** are consistent with M-dwarf photospheres below 5 µm; the origins of their 12–22 µm W3/W4 fluxes remain unresolved. A source at the projected stellar position in a broad beam is not necessarily circumstellar.

SPHEREx tests hot or warm material, stars and AGN only to the extent that they emit measurable flux below 5 µm. It does not exclude the 100–275 K blackbodies fitted to A–G by Suazo et al. (2024) or the 99–130 K blackbodies fitted to H–J in Paper III. For a blackbody, Fν(5 µm)/Fν(16 µm) is about 0.00055 at 180 K. Normalizing a 137 K blackbody to F's 3.34 mJy at 22 µm gives 0.008 µJy at 4.7 µm and 0.025 µJy at 5.0 µm, of order 0.02 µJy. These monochromatic illustrations are not bandpass fits or upper limits.

## Sample and spectra

Spectral band intervals in µm are D1 [0.75, 1.12), D23 [1.12, 2.42), D4 [2.42, 3.82), D6 [4.42, 5.02), D56 [3.82, 5.02), and D46 [2.42, 5.02). No binned spectrum channel sits on a band boundary, so closed and half-open endpoint comparisons give identical selections.

Table 1. Gaia DR4 positions at J2017.5, inverse-parallax distances, and AllWISE **beam** photometry. Parentheses give catalog S/N.''',table(['ID','Gaia source','RA, Dec (deg)','pc','G / BP-RP','RUWE','variability','W3 mJy','W4 mJy'],rows)]
    rows=[]
    for key,row in master.iterrows():
        if pd.isna(row.av_bt): continue
        rows.append([key,f'{row.teff_bt:.0f} / {row.chi2r_zero:.2f}',f'{row.d4_exc:+.1f} ({row.d4_sig:+.1f})',f'{row.d6_exc:+.1f} ({row.d6_sig:+.1f})',f'{row.av_teff:.0f} / {row.av_bt:.2f} / {row.av_chi2r:.2f}',f'{row.av_d4_exc:+.1f} ({row.av_d4_sig:+.1f})',f'{row.av_d6_exc:+.1f} ({row.av_d6_sig:+.1f})',f'{row.emp_d4_sig:+.1f} / {row.emp_d6_sig:+.1f}'])
    parts+=['Table 2. Stellar fits to λ ≤ 2.40 µm. Band residuals are in µJy with total-error S/N in parentheses. The debris control is outside the fitted M-star grid.',table(['ID','Av=0: K / χ²r','D4 zero','D6 zero','Av free: K / mag / χ²r','D4 fit','D6 fit','empirical D4 / D6 S/N'],rows),'''Av of 0.25–0.50 mag for nearby stars at roughly 146–300 pc is not independent evidence of extinction. Temperature, M-dwarf atmosphere mismatch and calibration can trade off against reddening. For A, χ²r falls from 2.17 to 1.26. The empirical spectrum stacks 3300–3400 K controls (01, 02, 03, 05, 10; leave one out when testing a member). It inherits the fitted BT-Settl Av in `compare_empirical`. Mismatch matters for 3600–3700 K stars and especially the G-type debris control. [SED figure](fig1_hephaistos_spherex_seds.png).

<img src="fig1_hephaistos_spherex_seds.png" alt="SPHEREx stellar spectra and their separation in wavelength from WISE W3 and W4">

## Astrometry and empirical calibration

Table 3. Offsets are east, north in arcseconds relative to the propagated Gaia star. D4−D23 and D56−D23 distances are in mas. D56 reports the statistical score followed by the score with a 50 mas floor added in quadrature to each differential coordinate error. The residual peak S/N is signed; position and 06b scores are square roots of fit improvements, not calibrated one-dimensional Gaussian significances. In 06b the star is fixed at D23; the reported separation is from D23, not from the listed coordinate origin. Explicitly named boundary bands are **not localizations**; no half-grid positional error is assigned.''']
    rows=[]
    for key,row in master.iterrows():
        flags=[band for band in ('D1','D23','D4','D56','D46_resid','D56_resid','df2') if pd.notna(row.get(band+'_boundary')) and row[band+'_boundary']]; boundary=', '.join(b.replace('df2','06b') for b in flags) or 'none'
        rows.append([key,f'{value(row.d4_23_mas)} ({value(row.d4_23_sig)})',f'{value(row.d56_23_mas)} ({value(row.d56_23_sig)} / {value(row.d56_23_sig_floor50,2)})',f'{value(row.res46_dra,2)}, {value(row.res46_ddec,2)}',f'{value(row.res46_sig_pos)} / {value(row.res46_pk_snr)}',f'{value(row.df2_dra,2)}, {value(row.df2_ddec,2)}; {value(row.df2_sep,2)} ({value(row.df2_sig)})',f'{value(row.pah_lam,3)} ({value(row.pah_sig)})',boundary])
    parts+= [table(['ID','D4−23 (stat)','D56−23 (stat / floor)','D46 RA, Dec','D46 pos / peak','06b RA, Dec; sep (score)','PAH µm (score)','boundary bands'],rows)]
    metrics=['res46_sig_pos','res46_pk_snr','d4_23_sig','d56_23_sig','df2_sig','pah_sig','d4_sig','d6_sig','av_d4_sig','av_d6_sig','emp_d4_sig','emp_d6_sig']; rows=[]
    for metric in metrics: rows.append([metric,*[value(val) for val in negatives[metric]],f'{negatives[metric].min():.1f} to {negatives[metric].max():.1f}'])
    parts+=['Table 4. Full negative-control distributions, not a selection of quiet examples.',table(['score',*[key[-2:] for key in negatives.index],'range'],rows),'''The master CSV gives upper-tail empirical ranks, (1 + number of controls at or above the tabulated score)/(1 + number compared), excluding the test object itself. These small-sample ranks are descriptive, not population false-alarm probabilities. The positive-only 06b scan searches roughly 400 correlated positions; the residual and PAH wavelength scans also select their maxima. Even for a regular two-coordinate fit, √Δχ² with two degrees of freedom is not a one-dimensional Gaussian z-score. A flat positive-only surface can select an arbitrary corner and return a negative signed peak.

The 41.1, 63.1 and 57.1 mas D56−D23 displacements of the bright debris, 04 and 10 controls motivate a sensitivity range of 45–60 mas, not a precisely measured universal noise model. Individual 45, 50 and 60 mas results are archived. [Controls and offsets](fig2_controls_and_offsets.png).

<img src="fig2_controls_and_offsets.png" alt="Astrometric and spectral diagnostic scores for all candidates and controls">

## Attribution by target''']
    parts.append(f"An instructive counterexample is control 04: its boundary-clipped 06b score is {master.loc['NegCtrl_04','df2_sig']:.1f}, compared with {master.loc['F','df2_sig']:.1f} for F and {master.loc['I','df2_sig']:.1f} for I. Both target maxima also reach the scan boundary. The formal scores alone cannot identify their emitters.")
    a=master.loc['A']; parts.append(f"**A.** The {a.d56_23_mas:.1f} mas displacement has statistical score {a.d56_23_sig:.1f}; with 45, 50 and 60 mas floors the scores are {a.d56_23_sig_floor45:.2f}, {a.d56_23_sig_floor50:.2f} and {a.d56_23_sig_floor60:.2f}. The blind residual is ({a.res46_dra:+.2f}, {a.res46_ddec:+.2f}) arcsec. Propagating DR4 pmDec = −88.89 mas/yr removes the apparent radio coincidence. Ren et al. report 1.24–1.75 mJy at 1.18–3.26 arcsec, weighted mean 1.27 ± 0.34 arcsec. CASDA low2 instead gives 1.86 mJy at 0.51 arcsec from the **J2017.5** star. Different beams and CASDA positional uncertainties (making the 1.55–2.08 arcsec residual separations about 1.6σ for low2, 3.7σ for mid and 1.8σ for high in per-coordinate CASDA units) preclude identifying the NE residual with a specific radio centroid.")
    epochs=pd.read_csv(OUT/'A_epoch_offsets.csv');rows=[]
    for survey,data in epochs.groupby('survey',sort=False):
        ep=data.set_index('frame'); obs=ep.loc['ASKAP']; now=ep.loc['SPHEREx'];rows.append([survey,int(obs.sbid),obs.mid_utc,f'{obs.dra:+.3f}, {obs.ddec:+.3f}',f'{now.dra:+.3f}, {now.ddec:+.3f}',f'{obs.e_ra_arcsec:.2f}, {obs.e_dec_arcsec:.2f}',f'{now.sep_residual:.3f}'])
    parts+=[table(['A survey','SBID','scan midpoint UTC','offset at scan','offset at J2025.95','CASDA σ_RA, σ_Dec (arcsec)','distance to residual at J2025.95'],rows),'''**B.** The red continuum and eastward chromatic shift support contamination. Across D6 the per-bin residuals span +1.14 to +3.83 in S/N. Ren et al. give 2.01–2.90 mJy; 3.94 mJy is the distinct CASDA low2 measurement. A forced fit at the radio position is not a blind identification.

**C.** Ren et al. identify a VMC source about 3.5 arcsec north, toward the W3 displacement. The sub-5 µm photospheric spectrum does not independently identify it. Negative forced flux at the VMC prior is a subtraction diagnostic, not a negative luminosity.

**D and E.** The one-dimensional excess, D46 residual map and 06b scan are unseeded. The forced companion spectra are **not blind**: D uses the MIRI galaxy and E uses Ren et al.'s W3 centroid (`E_W3_sb`). Ren et al. already measured W3 displacements of 1.31 arcsec ENE (D) and 1.15 arcsec NW (E). Zackrisson et al. obtained 4.9–24 µm spectroscopy plus F560W, F1000W and F1500W imaging. D's MIRI star–galaxy separation at J2025.6 is about 1.12–1.15 arcsec at PA 36 degrees; the published F560W deblending already gives about 116 µJy for the galaxy. E's F560W stellar position is (60.5325741, −10.9112376) deg; their Fig. 1 explicitly does **not** give a reliable single centroid for the clumpy galaxy. A bright clump overlaps the star. The galaxies have z ≈ 0.92 and 0.4104, respectively.''']
    d,e=master.loc['D'],master.loc['E'];ctrl=master.loc['NegCtrl_02']; parts.append(f"D and E have D56−D23 statistical scores {d.d56_23_sig:.1f} and {e.d56_23_sig:.1f}. D4−D23 gives {d.d4_23_sig:.1f} and {e.d4_23_sig:.1f}, and 06b gives {d.df2_sig:.1f} and {e.df2_sig:.1f}, all within the negative-control envelopes. E's PAH peak at {e.pah_lam:.3f} µm ({e.pah_sig:.1f}) is weaker than control 02 at {ctrl.pah_lam:.3f} µm ({ctrl.pah_sig:.1f}); it is not a blind PAH or redshift detection. Only two targets exceed the negative-control PAH-scan maximum of 2.9: D peaks at 4.162 µm (score 4.6 across bins spanning 4.09–4.24 µm; at z = 0.922 this corresponds to rest-frame 2.165 µm near Brγ rather than 3.3 µm PAH), and I peaks at 4.622 µm (score 3.1, driven by a single two-exposure bin of +519 µJy at 4.615 µm rather than a multi-bin feature).")
    inj=pd.read_csv(OUT/'F_injection_test.csv').set_index('case'); mom=pd.read_csv(OUT/'F_w3_moments.csv').set_index('radius_arcsec')
    parts+=[f'''**F.** Ren et al. had already identified VHS J051346.73−251104.1 (LS 10995315274417954). The three previously proposed eastern priors are LS 10995315274417954 (8.13 arcsec NE), CatWISE J051346.94−251119.2 (9.72 arcsec SE) and LS 10995315274417942 (7.17 arcsec SE); their eastward shifts cannot cancel. The long-wave Legacy assignment to LS 7954 is coupled to LS 7955 only 1.8 arcsec away (W3 approximately +1547 versus −471 µJy). Negative forced SPHEREx fluxes at LS 7918, 7997 and 7828 and the small observed chromatic displacement undermine an attribution based on signs of individual fitted coefficients. Forward ePSF injection of these three eastern forced companion fluxes into synthetic Star F frames ([injection test](catalogs/stage1/F_injection_test.csv)) predicts D56−D23 shifts of {inj.loc['d56_three_eastern_d46','d56_23_mas']:.1f} mas (D56 injection, +{inj.loc['d56_three_eastern_d46','d56_23_dra_mas']:.1f} mas east) to {inj.loc['d23_d56_three_eastern_bands','d56_23_mas']:.1f} mas (band-specific D23/D56 injection, +{inj.loc['d23_d56_three_eastern_bands','d56_23_dra_mas']:.1f} mas east), compared with the observed 15.7 mas. Ren et al.'s W3 centroid lies 0.70 ± 0.34 arcsec from the star (0.43 arcsec east, 0.55 arcsec north), consistent with the Atlas brightest pixel; a flux-weighted Atlas W3 centroid ([aperture moments](catalogs/stage1/F_w3_moments.csv)) is aperture dependent ({mom.loc[6.0,'dra_arcsec']:+.2f}, {mom.loc[8.0,'dra_arcsec']:+.2f} and {mom.loc[10.0,'dra_arcsec']:+.2f} arcsec east within 6, 8 and 10 arcsec). The direct WISE null experiment below fails; the W3/W4 excess is not localized.''', '''**G.** Ren et al. (2025), not the classification table in Ren et al. (2026), confirmed the eastern VLBI AGN. The redward SPHEREx displacement is consistent with that identification. The signed EVN-prior fit need not give physical fluxes in the blue.

**H.** The roughly 2.6 arcsec W3 shift and a faint northeastern PSF-like object in Ren et al. warrant follow-up. The low-S/N WISE position and boundary-clipped SPHEREx residual do not isolate a 12–22 µm emitter.

**I.** LS 10995505503933934 is a PSF source with CatWISE W1−W2 ≈ 0.01 mag. Legacy assigns it −13.7 µJy in W3 (about −0.1 S/N), versus +383 µJy (2.8 S/N) at the star. Ren et al.'s W4 centroid is northwest (roughly −1.2, +3.0 arcsec), not toward that northeastern prior. Forced SPHEREx extraction on LS 10995505503933934 yields D46 = +54.4 ± 7.1 µJy (score +7.6), but a positive forced coefficient and a clipped residual do not identify a galaxy.

**J.** Ren et al.'s W3/W4 centroids point ESE/NNE, and their optical/NIR blend extends northeast. The `J_uncat_NW` prior (3.3 arcsec NW) is an ad hoc test position matching the corner-clipped D46 residual quadrant rather than Ren et al.'s blend, and does not establish the mid-infrared emitter. Use the Av-fit fluxes in Table 2 with the Av-fit temperature, not the Av=0 residuals.

## Atlas rotation experiment

An elliptical Gaussian was fitted to bright, isolated, unsaturated, stellar-color field sources on F's actual Atlas tile. Widths below are measured minor × major FWHM (arcsec). Each band uses its recorded mid-observation epoch and a field-star flux calibration. The test compares a star plus sky with the same model plus three companions. Raw RSS gains in image units are not independent-pixel Δχ². We repeat the entire constrained fit at three rotations and nonoverlapping blank positions. The latter retain Atlas pixel correlations; the empirical tail fraction is (1 + exceedances)/(1 + placements). Rotating the pattern tests residuals of the bright star as well as sky noise. Gaussian PSF mismatch, blends and the small W4 calibrator sample limit flux accuracy.''']
    psf=pd.read_csv(OUT/'F_psf_summary.csv');trials=pd.read_csv(OUT/'F_psf_trials.csv');rows=[]
    for rec in psf.itertuples():
        real=trials[(trials.band==rec.band)&(trials.kind=='target')].sort_values('deg');rows.append([f'W{rec.band}',rec.n_cal,f'{rec.fwhm_minor:.2f} × {rec.fwhm_major:.2f}',f'{rec.beam_pixels:.1f}',', '.join(f'{max(0,v):.3g}' for v in real.pos_gain),rec.n_empty,f'{rec.empty_p:.3f}',str(rec.all_positive)])
    parts += [table(['band','stars','FWHM','pixels/beam','non-negative-constrained RSS gains: 0°, 90°, 180°, 270°','blanks','blank p','all signed fluxes positive'],rows),'[Every signed and constrained trial](catalogs/stage1/F_psf_trials.csv) and [calibrators](catalogs/stage1/F_psf_calibrators.csv). Neither W3 nor W4 beats all rotations or yields an all-positive signed decomposition. The W1/W2 evidence is not a substitute for a W3/W4 attribution.']
    parts+=['## Forced spectra and controls','The per-exposure covariance is scaled up for poor reduced χ². Band errors include excess inter-bin scatter and a non-averaging 3% flux floor; neither removes covariance between close priors. Signed estimates are retained. Selected examples (µJy); [all bands and priors](catalogs/stage1/companion_bands.csv) (including alternate priors for B and G).']
    show=comp[((comp.key=='F')&comp.prior.str.contains('7918|7997|7828|7942|7954|7955|CatW')&(comp.band=='D46'))|((comp.key=='I')&comp.prior.str.contains('933934')&(comp.band=='D46'))|((comp.prior.str.startswith(('VMC','J_uncat')))&(comp.band=='D23'))|((comp.prior.str.startswith('EVN'))&(comp.band=='D1'))|((comp.prior.str.startswith(('JWST','E_W3','RACS_high')))&(comp.band=='D46'))]
    parts.append(table(['target','prior','band','flux ± error','score'],[[r.key,r.prior,r.band,f'{r.flux_uJy:+.1f} ± {r.error_uJy:.1f}',f'{r.score:+.1f}'] for r in show.itertuples()]))
    parts.append('B uses the high-band radio prior in the main solution, G the EVN prior. The separate RACS-mid (B) and nearly coincident Tractor (G) spectra are alternative fits, not additional components in that solution.')
    iras=pd.read_csv(OUT/'IRAS_expanded.csv'); short=iras[iras.band=='D23'].set_index('variant'); old,new=short.loc['all_priors'],short.loc['omit_inner_2arcsec']
    parts+= [f'''**IRAS 16329+8252 is not a validated PAH control.** The manifest and exposure WCS use the AllWISE galaxy (246.8368449, +82.7607835 deg), not the erroneous alternate downloader coordinates. Both channels clipping at (−5.5, +5.5) arcsec gives missing differential astrometry, not 0 mas. Enlarging the grid to ±20 arcsec gives D23 ({old.best_dra_arcsec:+.2f}, {old.best_ddec_arcsec:+.2f}); omitting the 1.08 arcsec Gaia neighbor gives ({new.best_dra_arcsec:+.2f}, {new.best_ddec_arcsec:+.2f}). The apparent displacement is highly prior-dependent. In the original spectrum the 3.369 µm bin has only two exposures, 1134 ± 142 µJy (statistical), next to −116 µJy at 3.292 µm. Do not interpret the associated scan peak as a recovery. [Expanded grids](catalogs/stage1/IRAS_expanded.csv) and [exposure diagnostics](catalogs/stage1/IRAS_exposures_all_priors.csv).

**Other controls.** W0735 provides a strong PAH comparison. The debris control is the Hα-emitting G-type extreme-debris candidate of Contardo & Hogg (DR4 Teff 5873 K), not an M dwarf. Its 4200 K Av fit hits the top of the M-star grid and has poor χ²r; the 5000 K Av=0 solution is a different model. Neither is a precision stellar temperature. The 52-row Gaia cross-match is from an FGK-selected study.

**NegCtrl_09.** The 0.312 arcsec REX component LS 10995318013306723 (with `fracflux_w2` = 4.30) is not at the 3.03 arcsec southern residual or the 06b corner (+4.5, −4.5). If real with a roughly flat W2-to-D6 Fν it would add about 300 µJy (W2 = 295 µJy), versus +80 ± 40 µJy measured. A Tractor deblending artifact near the G=16.45 star is plausible. Keep this object in the null distribution. [DR10 field](catalogs/stage1/NegCtrl_09_tractor_brick.csv).

## Archive evidence

Counts below are rows within the recorded search cone or intersecting footprints, not identifications. Zero entries in a catalog do not demonstrate image coverage or give a flux upper limit. An error is not a non-detection. W1/W2-only unWISE and reactivated NEOWISE are checks on blends, not independent W3/W4 epochs. AllWISE `p3am_cdd` is an Atlas coadd; the multiepoch source table is `allwise_p3as_mep`, distinct from `p1bs_psd` Level 1b single-frame detections. [Queries, endpoints, radii, times and status](catalogs/stage1/inventory.csv).''']
    inv=pd.read_csv(OUT/'inventory.csv'); items=inv[inv.target.isin(list('FHIJ'))]; rows=[]
    parts.append('The [IRSA table inventory](catalogs/stage1/WISE_product_schema.csv) does not list an AllWISE single-frame TAP table named `p3al_ep`. The time series here use cryogenic Level 1b measurements and reactivation exposures, not Atlas coadds relabelled as individual frames.')
    for archive,subset in items.groupby('archive'):
        cells={r.target:('error' if r.status!='ok' else (str(int(r.matches)) if pd.notna(getattr(r,'matches',np.nan)) else str(int(r.rows)) if pd.notna(r.rows) else 'image')) for r in subset.itertuples()}; rows.append([archive,*[cells.get(key,'not queried') for key in 'FHIJ']])
    parts+=[table(['search','F','H','I','J'],rows),'The official [DR10 Tractor brick extracts](catalogs/stage1/tractor_brick_queries.csv) retain fitbits, fracflux, ivars and signed fluxes independently of the TAP service. The [epoch offsets](catalogs/stage1/A_epoch_offsets.csv) use CASDA catalog RA/Dec, not the optional declination correction. [Image checks](catalogs/stage1/image_checks.csv) list inspected frames and failure states. Point-source catalog matches, cirrus on arcminute scales and broad radio or far-infrared beams do not assign a WISE excess to an individual object.']
    flags=pd.read_csv(OUT/'wise_target_flags.csv',dtype={'cc_flags':str,'moon_lev':str}).set_index('key');light=pd.read_csv(OUT/'single_epoch_quality.csv'); cirrus=pd.read_csv(OUT/'cirrus_contrast.csv');rows=[]
    field=pd.read_csv(OUT/'field_forced_photometry.csv').set_index('ls_id'); rows_phot=[]
    for sid in [10995315274417921,10995315274417954,10995315274417955,10995408501213684,10995408501213714,10995408501213689,10995408501213699,10995505503933909,10995505503933934,10995551421076378,10995551421076405]:
        src=field.loc[sid];rows_phot.append([src.key,sid,src.type,f'{src.sep:.2f}',f'{src.w3_ujy:+.1f} ({src.w3_snr:+.1f})',f'{src.w4_ujy:+.1f} ({src.w4_snr:+.1f})'])
    parts.extend(['Selected **signed** Legacy DR10 forced coefficients (µJy; formal S/N). In H a bright northern SER model is paired with a strongly negative nearby PSF model. In J a southeastern optical prior receives part of W3, but not a significant positive W4 flux. Neither gives a unique broadband counterpart. [All priors and CatWISE associations](catalogs/stage1/field_forced_photometry.csv).',table(['field','LS ID','type','sep (arcsec)','W3','W4'],rows_phot)])
    checks=pd.read_csv(OUT/'image_checks.csv').set_index(['target','kind','band']); positions=[]
    for key in 'FHIJ':
        cells=[]
        for kind,band in [('Atlas',3),('unWISE',3),('Atlas',4),('unWISE',4)]:
            seen=checks.loc[[(key,kind,band)]].iloc[0];cells.append(f'{seen.peak_dx:+.1f}, {seen.peak_dy:+.1f}')
        positions.append([key,*cells])
    parts.extend(['Brightest pixel inside 8 arcsec of the catalog J2017.5 position (east, north; arcsec). These comparisons use the original four-band images, not the unWISE W1/W2 source catalog. Peaks are pixelized and background-sensitive, not fitted component positions. [Optical grz FITS and RGB checks](catalogs/stage1/legacy_cutout_stats.csv).',table(['field','Atlas W3','unWISE W3','Atlas W4','unWISE W4'],positions)])
    for key in 'FHIJ':
        flag=flags.loc[key]; q=light[light.key==key].set_index(['mission','band']); bg=cirrus[cirrus.key==key].set_index('map'); v=q.loc['reactivation',2];cryo=q.loc['cryo'];rows.append([key,f'{flag.cc_flags} / {flag.moon_lev}',f'{flag.nb} / {flag.na}',value(flag.nearest_bright_arcsec,0),f'{cryo.loc[3].n_good} / {cryo.loc[4].n_good}',f'{v.n_good} / {v.n}; {v.n_visits}',f'{v.visit_min:.3f}–{v.visit_max:.3f}',f'{bg.loc["iras"].contrast_mad:+.2f} / {bg.loc["planck"].contrast_mad:+.2f}'])
    parts += ['AllWISE/NEOWISE quality follow-up. Bright neighbors within 15 arcmin meet W1<8, W2<7, W3<4 or W4<1 mag; n/a means none in this cut. Single-frame counts require S/N ≥3, valid uncertainty, good frame quality and no band-specific contamination or moon mask. Visit medians are descriptive; they do not measure variability of a putative cold companion.',table(['ID','cc / moon','nb / na','nearest bright (arcsec)','cryo W3 / W4 good','NEO W2 good / all; visits','W2 median range (mag)','IRIS / Planck contrast (MAD)'],rows),'The [individual flags](catalogs/stage1/wise_target_flags.csv) include saturation, profile-fit quality and aperture flags. Negative SAA separations and moon-flag counts are retained in the [single-exposure audit](catalogs/stage1/single_epoch_quality.csv), not interpreted as astrophysical variability. No flagged diffraction spike or nearby bright-star halo can by itself explain or exclude a blend; the [cirrus contrasts](catalogs/stage1/cirrus_contrast.csv) compare the central region with a local annulus on one-degree maps, not at WISE resolution. Original four-band **unWISE coadds**, including W3/W4, reprocess much the same cryogenic exposures; the unWISE point-source catalog and post-cryogenic NEOWISE light curves are W1/W2 only. Image peak pixels in the archive are not precision centroids.', 'MAST returned zero JWST product centers in the 1.2 × 1.0 degree pointing boxes around F, H, I and J, whereas the same query recovers products around D. These are pointing searches, not a claim about all mosaic edges. The secondary ESA JWST footprint view also misses the known D observation and is not used to establish absence. The ALMA ObsCore footprint search returned no overlapping public entries in these four fields. Neither result supplies a flux upper limit. Spitzer results distinguish AOR pointings from high-level product footprints and SEIP source entries; failed legacy endpoints are not evidence of missing observations.']
    mast=inv[inv.archive=='mast_position_count'].set_index('target'); results=', '.join(f"{key}: {int(mast.loc[key,'matches'])}" if key in mast.index and mast.loc[key,'status']=='ok' else f'{key}: unavailable' for key in 'DFHIJ')
    parts.append(f'The independent MAST filtered positional search (10 arcsec, JWST collection) returns these observation-record counts: {results}. D is a positive field check. A record count is not a count of independent telescope visits. The inventory contains {len(inv)} distinct target/service queries, {sum(inv.status=="error")} of which returned errors. Image downloads and official Tractor brick checks are tabulated separately.')
    if (OUT/'superseded_requests.jsonl').exists(): parts.append('The [retry history](catalogs/stage1/superseded_requests.jsonl) retains superseded requests from the supplemental MAST checks.')
    parts+=['''## Provenance

Gaia DSC joint class is `unclassified` for all ten; the UCA classifications are `STAR_M_*`. Astrometric and variability indicators describe the stars, not the location of the W3/W4 emission. The direct grids reach ±5.5 arcsec (coarse ±5 plus fine ±0.5); residual grids reach ±5.0 arcsec and 06b searches ±4.5 arcsec. A maximum at any fine-grid edge is censored even inside these outer bounds. Every affected band is listed in Table 3.

[Master measurements and empirical ranks](master_summary_table.csv), [06b scan results](centroids/dipole_free_d46_test.csv), [spectra](spectra/), [centroid summaries](centroids/), [negative-control sample](negative_controls.csv). Rebuild from the archived L2 cutouts with `04_pipeline_worker.py`, then `06b_dipole_free_offset_check.py`, `06c_field_diagnostics.py`, `08_compile_report_tables.py`, `07_make_figures.py` and `08b_write_stage1_report.py`. The tables and figures use the same measured quantities; rounding is for display.

Primary sources (archived locally): [Suazo et al. 2024, Paper II](literature/2405.02927/); [Paper III, secondary sample](literature/2607.25701/); [Ren et al. 2025, VLBI](literature/2501.05152/); [Ren et al. 2026, WISE and catalog astrometry](literature/2607.03619/); [Zackrisson et al. 2026, Paper IV](literature/2607.09460/); [Contardo & Hogg 2024](literature/2403.18941/).''']
    parts.append('For a serialized local rebuild run `sh stage1_run.sh`; add `--archives` to retry missing archive queries. Set `REFIT_RAW=1` to re-extract the single-source spectra rather than use the archived exposure photometry. See the [referee disposition index](catalogs/stage1/referee_dispositions.csv), `catalogs/stage1/verification.json` and `stage1_files.csv` for the checks and generated files.')
    return '\n\n'.join(parts)+'\n'


if __name__=='__main__':
    master=pd.read_csv(ROOT/'master_summary_table.csv').set_index('key'); comps=companion_data()
    for path,text in [(OUT/'companion_bands.csv',comps.to_csv(index=False)),(ROOT/'REPORT_SPHEREX_HEPHAISTOS.md',report(master,comps))]:
        if '--check' in sys.argv:
            assert path.read_text()==text, f'Stale {path.name}'
        else: path.write_text(text)
