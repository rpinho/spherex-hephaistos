"""Independent spatial checks for IRAS 16329 and epoch audit for candidate A."""
import json
from importlib.machinery import SourceFileLoader
from pathlib import Path

import numpy as np
import pandas as pd
from astropy.coordinates import SkyCoord
from astropy.time import Time
from astropy import units as u

ROOT=Path(__file__).resolve().parent
OUT=ROOT/'catalogs/stage1'
worker=SourceFileLoader('worker',str(ROOT/'04_pipeline_worker.py')).load_module()


def radio_epochs():
    row=worker.get_target_catalog()['A']; epochs=pd.read_csv(OUT/'A_racs_epochs.csv').set_index('obs_id')
    summary=json.loads((ROOT/'centroids/A_summary.json').read_text()); rows=[]
    for survey,sbid in [('low2',38954),('mid',21564),('high',36148)]:
        entry=pd.read_csv(OUT/f'A_racs_{survey}.csv').iloc[0]; obs=epochs.loc[f'ASKAP-{sbid}']; assert obs.target_name==entry.field_id
        mid=Time((obs.t_min+obs.t_max)/2,format='mjd'); pos=SkyCoord(entry.ra,entry.dec,unit='deg')
        for frame,epoch in [('Gaia',2017.5),('ASKAP',mid.jyear),('SPHEREx',2025.95)]:
            star=SkyCoord(row['ra']*u.deg,row['dec']*u.deg,pm_ra_cosdec=row['pmra']*u.mas/u.yr,pm_dec=row['pmdec']*u.mas/u.yr,obstime=Time(row['ref_epoch'],format='jyear')).apply_space_motion(new_obstime=Time(epoch,format='jyear'))
            dx,dy=star.spherical_offsets_to(SkyCoord(pos.ra,pos.dec,obstime=star.obstime)); dx,dy=dx.arcsec,dy.arcsec
            rows.append(dict(survey=survey,sbid=sbid,mid_utc=mid.isot,frame=frame,epoch=epoch,star_ra=star.ra.deg,star_dec=star.dec.deg,dra=dx,ddec=dy,sep=np.hypot(dx,dy),e_ra_arcsec=float(entry.e_ra)*3600,e_dec_arcsec=float(entry.e_dec)*3600,e_dec_corr_arcsec=float(entry.e_dec_corr)*3600,sep_residual=np.hypot(dx-summary['cent_D46_resid_best_dra_arcsec'],dy-summary['cent_D46_resid_best_ddec_arcsec']) if frame=='SPHEREx' else np.nan))
    pd.DataFrame(rows).to_csv(OUT/'A_epoch_offsets.csv',index=False)


def f_injection_test():
    info=worker.get_target_catalog()['F']; nc=pd.read_csv(ROOT/'catalogs/gaia_dr4_neighbors_60arcsec.csv',dtype={'source_id':np.int64})
    neigh=worker.get_dr4_neighbors(info['ra'],info['dec'],cache_df=nc); patches=worker.cm.preload_target_patches('F',info,neigh,worker.eng.CalibrationBank(),win_half=10)
    spec=pd.read_csv(ROOT/'spectra/F_btfit.csv'); bt_pred=lambda lam: float(np.interp(lam,spec.lambda_um,spec.bt_pred_uJy))
    p_7954=(78.444805,-25.184464); p_catw=(78.445614,-25.188683); p_7942=(78.444466,-25.188434)
    cases=[
        ('d56_three_eastern_d46', {'D56':[(*p_7954,106.3),(*p_catw,71.0),(*p_7942,55.3)]}),
        ('d23_d56_three_eastern_bands', {'D23':[(*p_7954,109.3),(*p_catw,33.7),(*p_7942,23.7)],'D56':[(*p_7954,14.2),(*p_catw,62.6),(*p_7942,77.5)]}),
    ]
    rows=[]
    for case,comps_by_band in cases:
        synth=[]
        for p in patches:
            p2=dict(p); p2['neigh_cols']=[]
            st_s,xll_s,yll_s=worker.eng.render_epsf_stamp_centered(p['epsf'],p['tx']-p['x0'],p['ty']-p['y0'],stamp_size=11,unit_flux=True)
            img=(bt_pred(p['lambda_um'])/p['conv'])*worker.eng._place_stamp_in_window(st_s,xll_s,yll_s,p['wh'],p['ww'])
            lam=p['lambda_um']; band='D23' if 1.12<=lam<2.42 else 'D56' if 3.82<=lam<5.02 else None
            if band in comps_by_band:
                for cra,cdec,f_uJy in comps_by_band[band]:
                    cx,cy=p['wcs'].world_to_pixel_values(cra,cdec)
                    st,xll,yll=worker.eng.render_epsf_stamp_centered(p['epsf'],float(cx)-p['x0'],float(cy)-p['y0'],stamp_size=11,unit_flux=True)
                    img=img+(f_uJy/p['conv'])*worker.eng._place_stamp_in_window(st,xll,yll,p['wh'],p['ww'])
            p2['sub_img_raw']=img; synth.append(p2)
        r23=worker.cm.fast_joint_centroid_band(synth,1.12,2.42); r56=worker.cm.fast_joint_centroid_band(synth,3.82,5.02)
        dx=(r56['best_dra_arcsec']-r23['best_dra_arcsec'])*1000.; dy=(r56['best_ddec_arcsec']-r23['best_ddec_arcsec'])*1000.
        rows.append(dict(case=case,d56_23_dra_mas=round(dx,1),d56_23_ddec_mas=round(dy,1),d56_23_mas=round(float(np.hypot(dx,dy)),1)))
    pd.DataFrame(rows).to_csv(OUT/'F_injection_test.csv',index=False)


def iras():
    key='PosCtrl_PAH_IRAS16329'; info=worker.get_target_catalog()[key]
    cal=worker.eng.CalibrationBank(); neighbors=worker.get_dr4_neighbors(info['ra'],info['dec'])
    origin=SkyCoord(info['ra'],info['dec'],unit='deg'); seps=origin.separation(SkyCoord(neighbors.ra,neighbors.dec,unit='deg')).arcsec
    rows=[]
    for variant,neigh in [('all_priors',neighbors),('omit_inner_2arcsec',neighbors[seps>2])]:
        patches=worker.cm.preload_target_patches(key,info,neigh,cal,win_half=10)
        for band,low,high in [('D1',.75,1.12),('D23',1.12,2.42),('D4',2.42,3.82),('D56',3.82,5.02)]:
            result=worker.cm.fast_joint_centroid_band(patches,low,high,coarse_max_arcsec=20,coarse_step_arcsec=1,fine_half_arcsec=1,fine_step_arcsec=.1)
            rows.append(dict(variant=variant,band=band,**{label:result[label] for label in ['boundary','n_exp','best_dra_arcsec','best_ddec_arcsec','best_flux_uJy','snr_peak']}))
        raw=worker.eng.extract_target_spectrum(key,info,neigh,cal) if variant!='all_priors' else pd.read_csv(ROOT/f'spectra/{key}_raw.csv')
        raw[raw.lambda_um.between(3.23,3.49)].to_csv(OUT/f'IRAS_exposures_{variant}.csv',index=False)
        spec=worker.pilot.bin_spectrum(raw);spec.to_csv(OUT/f'IRAS_spectrum_{variant}.csv',index=False)
    pd.DataFrame(rows).to_csv(OUT/'IRAS_expanded.csv',index=False)


if __name__=='__main__':
    radio_epochs(); iras(); f_injection_test()
