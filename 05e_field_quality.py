"""Summarize flags, time series, native cirrus maps and known field priors."""
from pathlib import Path

import numpy as np
import pandas as pd
from astropy.coordinates import SkyCoord
from astropy.io import fits
from astropy.wcs import WCS
from PIL import Image

ROOT=Path(__file__).resolve().parent
OUT=ROOT/'catalogs/stage1'


def main():
    stars=pd.read_csv(ROOT/'catalogs/hephaistos_gaia_dr4.csv').set_index('label'); metrics=[]; light=[];cirrus=[]; neighbors=[]; optical=[]
    for key,star in stars.iterrows():
        ra=star.ra+(2010.3-star.ref_epoch)*star.pmra/3.6e6/np.cos(np.deg2rad(star.dec)); dec=star.dec+(2010.3-star.ref_epoch)*star.pmdec/3.6e6
        origin=SkyCoord(ra,dec,unit='deg'); field=pd.read_csv(OUT/f'{key}_allwise.csv',dtype={'cc_flags':str,'moon_lev':str})
        sep=origin.separation(SkyCoord(field.ra,field.dec,unit='deg')).arcsec;idx=np.argmin(sep);row=field.iloc[idx]
        fields=['designation','ph_qual','cc_flags','ext_flg','nb','na','moon_lev','rchi2',*[f'w{band}{attr}' for band in (1,2,3,4) for attr in ('sat','rchi2','flg')]]
        entry=dict(key=key,epoch=2010.3,sep=sep[idx],**row[fields].to_dict());metrics.append(entry)
        if key not in 'FHIJ': continue
        path=ROOT/f'cutouts_legacy/{key}_lsdr10.fits'; cube,header=fits.getdata(path,header=True); wcs=WCS(header,naxis=2);px,py=map(float,wcs.world_to_pixel_values(star.ra,star.dec))
        with Image.open(path.with_suffix('.jpg')) as rgb:
            for plane,band in zip(cube,header['BANDS']):
                optical.append(dict(key=key,band=band,x=px,y=py,width=plane.shape[1],height=plane.shape[0],rgb_size=str(rgb.size),finite_fraction=np.isfinite(plane).mean(),central_pixel=plane[round(py),round(px)],unit=header.get('BUNIT','native')))
        bright=pd.read_csv(OUT/f'{key}_bright_halo.csv'); entry['n_bright_15arcmin']=len(bright)
        if len(bright): entry['nearest_bright_arcsec']=min(origin.separation(SkyCoord(bright.ra,bright.dec,unit='deg')).arcsec)
        for survey in ('planck','iras'):
            data,header=fits.getdata(OUT/f'{key}_{survey}_cirrus.fits',header=True); yy,xx=np.indices(data.shape);dist=np.hypot(xx-(data.shape[1]-1)/2,yy-(data.shape[0]-1)/2); sky=data[(dist>=10)&(dist<=30)]; median=np.nanmedian(sky); mad=1.4826*np.nanmedian(abs(sky-median)); core=np.nanmedian(data[dist<3]);cirrus.append(dict(key=key,map=survey,center=core,annulus_median=median,annulus_mad=mad,contrast_mad=(core-median)/mad if mad else np.nan,unit=header.get('BUNIT','native map units')))
        for mission,catalog in [('cryo','wise_cryo'),('reactivation','neowise_gator')]:
            data=pd.read_csv(OUT/f'{key}_{catalog}.csv',dtype={'moon_masked':str,'cc_flags':str}); distance=origin.separation(SkyCoord(data.ra,data.dec,unit='deg')).arcsec;data=data.loc[distance<3].sort_values('mjd')
            for band in range(1,5 if mission=='cryo' else 3):
                magnitude=f'w{band}mpro'; error=f'w{band}sigmpro'; mask=(data.qual_frame>0)&(data.qi_fact>0)&(data.cc_flags.str[band-1]=='0')&(data.moon_masked.str[band-1]=='0')&(data[error]>0)&(data[f'w{band}snr']>=3)
                ok=data[mask].copy(); visit=(ok.mjd.diff().fillna(0)>10).cumsum(); med=ok.groupby(visit)[magnitude].median()
                light.append(dict(key=key,mission=mission,band=band,n=len(data),n_good=len(ok),n_moon=(data.moon_masked.str[band-1]!='0').sum(),n_saa_negative=(data.saa_sep<0).sum(),n_visits=len(med),first_mjd=data.mjd.min(),last_mjd=data.mjd.max(),median_mag=ok[magnitude].median(),visit_min=med.min(),visit_max=med.max()))
        tractor=pd.read_csv(OUT/f'{key}_tractor_brick.csv');wise=pd.read_csv(ROOT/'catalogs/hephaistos_catwise2020.csv').query('target_label==@key');cpos=SkyCoord(wise.ra,wise.dec,unit='deg')
        for src in tractor[tractor.sep_arcsec<12].itertuples():
            sk=SkyCoord(src.ra,src.dec,unit='deg'); sep=sk.separation(cpos).arcsec;near=wise.iloc[np.argmin(sep)];ent=dict(key=key,ls_id=src.ls_id,type=src.type,sep=src.sep_arcsec,fitbits=src.fitbits,catwise_sep=sep.min(),catwise=near.source_name if sep.min()<2 else None,catwise_w1_w2=near.w1mpro-near.w2mpro if sep.min()<2 else np.nan)
            for band in (1,2,3,4):
                flux=getattr(src,f'flux_w{band}');ivar=getattr(src,f'flux_ivar_w{band}');ent[f'w{band}_ujy']=flux*3.631;ent[f'w{band}_snr']=flux*np.sqrt(ivar) if ivar>0 else np.nan
            neighbors.append(ent)
    for name,rows in [('wise_target_flags',metrics),('single_epoch_quality',light),('cirrus_contrast',cirrus),('field_forced_photometry',neighbors),('legacy_cutout_stats',optical)]:pd.DataFrame(rows).to_csv(OUT/f'{name}.csv',index=False)


if __name__=='__main__':main()
