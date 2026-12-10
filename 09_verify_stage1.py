"""Fail closed on incoherent Stage 1 measurements, tables, report, and figures."""
import json
import hashlib
import os
from datetime import datetime
import re
from pathlib import Path
from importlib.machinery import SourceFileLoader

import numpy as np
import pandas as pd

ROOT=Path(__file__).resolve().parent
OUT=ROOT/'catalogs/stage1'
wk=SourceFileLoader('wk',str(ROOT/'04_pipeline_worker.py')).load_module()
compiler=SourceFileLoader('compiler',str(ROOT/'08_compile_report_tables.py')).load_module()
writer=SourceFileLoader('writer',str(ROOT/'08b_write_stage1_report.py')).load_module()
figures=SourceFileLoader('figures',str(ROOT/'07_make_figures.py')).load_module()


def reference_grid(info):
    neighbors=pd.read_csv(ROOT/'catalogs/gaia_dr4_neighbors_60arcsec.csv'); patches=wk.cm.preload_target_patches('A',info,neighbors.query("target_label=='A'"),wk.eng.CalibrationBank(),win_half=10)
    proj=[];null=0.
    for patch in patches[::max(1,len(patches)//6)]:
        basis=np.column_stack(patch['neigh_cols']+[np.ones(patch['wh']*patch['ww'])]);weights=patch['w']; weighted=basis*weights[:,None]; inverse=np.linalg.pinv(basis.T@weighted,rcond=1e-6)
        data=np.where(patch['bad_w'],0.,patch['sub_img_raw']).ravel(); residual=data-basis@(inverse@(weighted.T@data));null+=np.sum(weights*residual**2);proj.append((patch,basis,weighted,inverse,residual))
    for positive in (True,False):
        args=(proj,np.array([-.41,0.,1.77]),np.array([-2.03,.19]),np.cos(np.deg2rad(info['dec'])),null,positive)
        fast=wk.cm._eval_shift_grid(*args);slow=wk.cm._scalar_reference_grid(*args);np.testing.assert_allclose(fast,slow,rtol=1e-9,atol=1e-7)


def verify():
    catalog=wk.get_target_catalog(); masterpath=ROOT/'master_summary_table.csv'; master=pd.read_csv(masterpath).set_index('key')
    assert compiler.compile_tables().to_csv(index=False)==masterpath.read_text()
    assert set(master.index)==set(catalog) and master.index.is_unique
    scans=pd.read_csv(ROOT/'centroids/dipole_free_d46_test.csv').set_index('key')
    assert set(scans.index)=={key for key,info in catalog.items() if info['kind']!='pos_pah'} and scans.index.is_unique
    grid=wk.cm.load_btsettl_grid(); summaries=list((ROOT/'centroids').glob('*_summary.json'));assert len(summaries)==len(catalog)
    for path in summaries:
        text=path.read_text(); assert 'NaN' not in text and 'Infinity' not in text; summary=json.loads(text);key=summary['key'];row=master.loc[key]
        raw=pd.read_csv(ROOT/f'spectra/{key}_raw.csv');spec=pd.read_csv(ROOT/f'spectra/{key}_binned.csv'); assert len(raw)==row.n_raw==summary['n_raw'] and len(spec)==summary['n_binned']
        assert not np.isin(spec.lambda_um,[0.75,1.12,2.42,3.82,4.42,5.02]).any()
        manifest_text=(ROOT/f'cutouts/{key}/manifest.csv').read_text(); assert not any(item in manifest_text for item in ('/'+'Volumes/','/'+'Users/'))
        rebinned=wk.pilot.bin_spectrum(raw); np.testing.assert_allclose(rebinned[['n_obs','lambda_um','flux_uJy','flux_err_stat_uJy','flux_err_uJy']],spec[['n_obs','lambda_um','flux_uJy','flux_err_stat_uJy','flux_err_uJy']],rtol=1e-8,atol=1e-8)
        if key in scans.index:
            scan=scans.loc[key]; assert row.df2_sig==scan.sig_comp and row.df2_f==scan.f_comp_uJy
            assert abs(np.hypot(scan.dRA_comp-scan.dRA_d23,scan.dDec_comp-scan.dDec_d23)-scan.sep_comp)<.0051
            assert scan.boundary==(max(abs(scan.dRA_comp),abs(scan.dDec_comp))==4.5)
            bt=wk.cm.fit_btsettl_photosphere(spec,grid); np.testing.assert_allclose([bt['d4_exc_uJy'],bt['d6_exc_uJy']],[summary['bt_d4_exc_uJy'],summary['bt_d6_exc_uJy']],rtol=1e-9,atol=1e-8)
            fitted=bt['spec_with_model'];saved=pd.read_csv(ROOT/f'spectra/{key}_btfit.csv');np.testing.assert_allclose(fitted.bt_pred_uJy,saved.bt_pred_uJy,rtol=1e-10)
        for band in ('D1','D23','D4','D56','D46_resid','D56_resid'):
            prefix='cent_'+band+'_'; limit=5. if 'resid' in band else 5.5
            if prefix+'boundary' not in summary: continue
            xy=[summary[prefix+'best_'+axis+'_arcsec'] for axis in ('dra','ddec')];assert max(map(abs,xy))<=limit+.0001
            assert summary[prefix+'boundary']==row[band+'_boundary']
            if summary[prefix+'boundary']: assert summary[prefix+'sig_ra_arcsec'] is None and summary[prefix+'sig_dec_arcsec'] is None
        if summary['cent_D23_boundary'] or summary['cent_D56_boundary']: assert pd.isna(row.d56_23_mas)
        else:
            delta=np.array([summary['cent_D56_best_'+axis+'_arcsec']-summary['cent_D23_best_'+axis+'_arcsec'] for axis in ('dra','ddec')]); assert round(1000*np.linalg.norm(delta),1)==row.d56_23_mas
            errors=np.array([np.hypot(summary['cent_D56_sig_'+axis+'_arcsec'],summary['cent_D23_sig_'+axis+'_arcsec']) for axis in ('ra','dec')]);assert round(np.linalg.norm(delta/np.hypot(errors,.05)),2)==row.d56_23_sig_floor50
        named=set(summary.get('companion_d46',{})); alt=summary.get('alternate_prior');named|={alt} if alt else set()
        assert {f'{key}_comp_{label}_binned.csv' for label in named}=={p.name for p in (ROOT/'spectra').glob(f'{key}_comp_*_binned.csv')}
    comps=writer.companion_data();assert comps.to_csv(index=False)==(OUT/'companion_bands.csv').read_text()
    assert (comps.fit_role=='primary').sum()==190 and (comps.fit_role=='alternate').sum()==10
    text=(ROOT/'REPORT_SPHEREX_HEPHAISTOS.md').read_text();assert writer.report(master,comps)==text
    forbidden=[chr(0x2014),chr(33),'/'+ 'Volumes/', '/'+ 'Users/']; assert not any(item in text for item in forbidden)
    for link in re.findall(r'\]\(([^)]+)\)',text):assert (ROOT/link).exists(),link
    assert set(re.findall(r'<img src="([^"]+)"',text))=={'fig1_hephaistos_spherex_seds.png','fig2_controls_and_offsets.png'}
    for script in ROOT.rglob('*.py'):
        if '.venv' not in script.parts: assert not any(item in script.read_text() for item in forbidden[2:]),script
    phot=pd.read_csv(OUT/'field_forced_photometry.csv').set_index('ls_id'); comp=phot.loc[10995505503933934]; assert comp.type=='PSF' and round(comp.catwise_w1_w2,2)==.01 and round(comp.w3_ujy,1)==-13.7
    b=pd.read_csv(ROOT/'spectra/B_btfit.csv').query('det==6');assert (round(b.bt_resid_sigma.min(),2),round(b.bt_resid_sigma.max(),2))==(1.14,3.83)
    assert len(pd.read_csv(ROOT/'catalogs/ch24_gaia_dr4.csv'))==52
    np.testing.assert_allclose(master.loc['J',['av_d4_exc','av_d6_exc','d4_exc','d6_exc']].astype(float),[35.7,-19.8,103,-84],atol=1.)
    assert tuple(master.loc[['D','E'],'d56_23_sig'])==(.4,1.3) and tuple(master.loc[['D','E'],'d4_23_sig'])==(3.2,4.2)
    np.testing.assert_allclose(master.loc[['E','NegCtrl_02'],['pah_lam','pah_sig']],[[4.655,2.5],[4.639,2.9]])
    np.testing.assert_allclose(master.loc[['D','E','F','I','NegCtrl_04'],'df2_sig'],[2.5,4.2,12.7,8.4,17.8])
    np.testing.assert_allclose(master.loc['A',['d56_23_mas','d56_23_sig','d56_23_sig_floor45','d56_23_sig_floor50','d56_23_sig_floor60']].astype(float),[108.4,6.9,2.28,2.07,1.75])
    np.testing.assert_allclose(master.loc[['PosCtrl_Debris_CH','NegCtrl_04','NegCtrl_10'],'d56_23_mas'],[41.1,63.1,57.1])
    assert master.loc['PosCtrl_Debris_CH','av_teff']==4200 and master.loc['PosCtrl_Debris_CH','teff_bt']==5000
    assert all(pd.isna(master.loc['PosCtrl_PAH_IRAS16329',col]) for col in ('d56_23_mas','d56_23_sig','d56_23_pa'))
    epochs=pd.read_csv(OUT/'A_epoch_offsets.csv').query("frame=='SPHEREx'").set_index('survey');np.testing.assert_allclose(epochs.loc[['mid','high'],['dra','ddec']], [[-.97,1.05],[1.15,-.79]],atol=.006)
    assert {'e_ra_arcsec','e_dec_arcsec'}.issubset(epochs.columns)
    inj=pd.read_csv(OUT/'F_injection_test.csv').set_index('case'); assert inj['d56_23_mas'].min()>80.
    mom=pd.read_csv(OUT/'F_w3_moments.csv').set_index('radius_arcsec'); assert np.allclose(mom.loc[[6.0,8.0,10.0],'dra_arcsec'],[0.10,-0.08,-0.21],atol=0.02)
    assert 10995318013306723 in set(pd.read_csv(OUT/'NegCtrl_09_tractor_brick.csv').ls_id)
    np.testing.assert_allclose(phot.loc[[10995315274417954,10995315274417955,10995505503933909],'w3_ujy'],[1547,-471,383],atol=1.)
    iras=pd.read_csv(OUT/'IRAS_spectrum_all_priors.csv'); peak=iras.iloc[np.argmin(abs(iras.lambda_um-3.369))];assert peak.n_obs==2 and round(peak.flux_uJy)==1134 and round(peak.flux_err_stat_uJy)==142
    expanded=pd.read_csv(OUT/'IRAS_expanded.csv').query("band=='D23'").set_index('variant');np.testing.assert_allclose(expanded.loc[['all_priors','omit_inner_2arcsec'],['best_dra_arcsec','best_ddec_arcsec']],[[-6.46,6.46],[-1.15,.07]],atol=.005)
    survey=pd.read_csv(ROOT/'catalogs/hephaistos_casda_racs.csv').query("survey=='RACS_low2'").set_index('target');assert (round(survey.loc['A','total_flux_mJy'],2),round(survey.loc['B','total_flux_mJy'],2))==(1.86,3.94)
    assert .00050 < (16/5)**3*np.expm1(14387.77/(16*180))/np.expm1(14387.77/(5*180)) < .00056
    cold=lambda wave:3340*(22/wave)**3*np.expm1(14387.77/(22*137))/np.expm1(14387.77/(wave*137))
    assert tuple(round(cold(wave),3) for wave in (4.7,5))==(.008,.025)
    assert all(pd.read_csv(OUT/f'{key}_mast_pointed_count.csv').matches.iloc[0]==0 for key in 'FHIJ') and pd.read_csv(OUT/'D_mast_pointed_count.csv').matches.iloc[0]>0
    assert all(pd.read_csv(OUT/f'{key}_mast_position_count.csv').matches.iloc[0]==0 for key in 'FHIJ') and pd.read_csv(OUT/'D_mast_position_count.csv').matches.iloc[0]>0
    psf=pd.read_csv(OUT/'F_psf_summary.csv').set_index('band'); trials=pd.read_csv(OUT/'F_psf_trials.csv'); assert len(psf)==4
    for band,group in trials.groupby('band'):
        target=group[group.kind=='target'].set_index('deg');blank=group[group.kind=='empty']; assert set(target.index)=={0,90,180,270} and len(blank)==psf.loc[band,'n_empty']
        assert (target.loc[0,'pos_gain']>target.loc[[90,180,270],'pos_gain'].max())==psf.loc[band,'beats_rotations']
        assert np.isclose((1+(blank.pos_gain>=target.loc[0,'pos_gain']).sum())/(1+len(blank)),psf.loc[band,'empty_p'])
    assert not psf.loc[[3,4],'beats_rotations'].any() and not psf.loc[[3,4],'all_positive'].any()
    inv=pd.read_csv(OUT/'inventory.csv');assert not inv.duplicated(['target','archive']).any()
    for rec in inv.itertuples():
        if rec.status=='ok':
            path=ROOT/rec.file; assert path.exists();
            if not pd.isna(rec.rows): assert len(pd.read_csv(path))==rec.rows,(rec.target,rec.archive)
    reference_grid(catalog['A']);figures.render(check=True)
    audit={'summaries':len(summaries),'dipole_scans':len(scans),'companion_band_means':int((comps.fit_role=='primary').sum()),'companion_band_means_total':len(comps),'archival_requests':len(inv),'archival_errors':int((inv.status=='error').sum()),'figures_verified_by_rerender':2,'report_verified_by_rerender':True,'result':'pass'}
    (OUT/'verification.json').write_text(json.dumps(audit,indent=2)+'\n');print(json.dumps(audit))


def file_manifest():
    dest=ROOT/'stage1_files.csv'; since=datetime.fromisoformat('2026-12-10T12:27:00+00:00').timestamp(); files=[]
    for folder,dirs,names in os.walk(ROOT):
        dirs[:]=[name for name in dirs if name not in ('.git',)]
        for name in names:
            path=Path(folder)/name
            if path==dest or path.is_symlink() or path.stat().st_mtime<since: continue
            rel=path.relative_to(ROOT); kind=('runtime' if '__pycache__' in rel.parts or rel.parts[0] in ('.venv','scratch') else 'pipeline' if len(rel.parts)==1 and path.suffix in ('.py','.sh') else rel.parts[0] if len(rel.parts)>1 else 'publication')
            with path.open('rb') as stream: digest=hashlib.file_digest(stream,'sha256').hexdigest()
            files.append(dict(file=str(rel),category=kind,bytes=path.stat().st_size,sha256=digest))
    files.append(dict(file=dest.name,category='manifest (self; no recursive hash)',bytes=None,sha256=None)); pd.DataFrame(files).sort_values('file').to_csv(dest,index=False)


if __name__=='__main__':verify();file_manifest()
