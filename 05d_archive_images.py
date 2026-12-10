"""Retrieve official DR10 brick catalogs and inspect WISE observations in native WCS."""
import io
import gzip
import json
import sys
import tarfile
from pathlib import Path
from importlib.machinery import SourceFileLoader

import numpy as np
import pandas as pd
import requests
from astropy.coordinates import SkyCoord
from astropy.io import fits
from astropy.table import Table
from astropy.wcs import WCS

ROOT=Path(__file__).resolve().parent
OUT=ROOT/'catalogs/stage1'
IMAGE=ROOT/'cutouts_wise'
archive=SourceFileLoader('archive',str(ROOT/'05c_archive_inventory.py')).load_module()
BASE='https://portal.nersc.gov/cfs/cosmo/data/legacysurvey/dr10'


def download(path,url,params=None):
    if not path.exists():
        res=requests.get(url,params=params,timeout=(8,100)); res.raise_for_status()
        payload=gzip.decompress(res.content) if res.content.startswith(b'\x1f\x8b') else res.content
        with fits.open(io.BytesIO(payload)) as hdul: hdul.verify('exception')
        path.write_bytes(res.content)
    return path


def sample():
    stars=pd.read_csv(ROOT/'catalogs/hephaistos_gaia_dr4.csv').set_index('label')
    stars.loc['NegCtrl_09',['ra','dec']]=pd.read_csv(ROOT/'negative_controls.csv').iloc[8][['ra','dec']].values
    return stars.loc[['F','H','I','J','NegCtrl_09']]


def bricks():
    prop=OUT/'legacy_bricks'; prop.mkdir(exist_ok=True)
    grid=Table.read(download(prop/'survey-bricks.fits.gz',BASE+'/survey-bricks.fits.gz'),hdu=1)
    grid.rename_columns(grid.colnames,[name.lower() for name in grid.colnames]); result=[]
    for key,star in sample().iterrows():
        ra,dec=star.ra,star.dec; delta=25/3600; cos=np.cos(np.deg2rad(dec)); selections=[]
        mask=(grid['ra1']<ra+delta/cos)&(grid['ra2']>ra-delta/cos)&(grid['dec1']<dec+delta)&(grid['dec2']>dec-delta)
        for name in grid['brickname'][mask]:
            path=prop/f'tractor-{name}.fits'; url=f'{BASE}/south/tractor/{name[:3]}/{path.name}'
            raw=Table.read(download(path,url),hdu=1); raw.rename_columns(raw.colnames,[col.lower() for col in raw.colnames]);
            sep=SkyCoord(ra,dec,unit='deg').separation(SkyCoord(raw['ra'],raw['dec'],unit='deg')).arcsec
            raw['sep_arcsec']=sep; rows=raw[(sep<=25)&raw['brick_primary']]; cols=[col for col in rows.colnames if rows[col].ndim==1]; frame=rows[cols].to_pandas()
            for col in frame.select_dtypes('object'):
                frame[col]=frame[col].map(lambda val: val.decode().strip() if isinstance(val,bytes) else val)
            frame['ls_id']=(frame.release.astype('int64')*2**40 + frame.brickid.astype('int64')*2**20 + frame.objid)
            selections.append(frame); result.append(dict(target=key,brick=str(name),url=url,rows=len(frame),radius_arcsec=25))
        pd.concat(selections).sort_values('sep_arcsec').to_csv(OUT/f'{key}_tractor_brick.csv',index=False)
    pd.DataFrame(result).to_csv(OUT/'tractor_brick_queries.csv',index=False)


def measure(data,header,ra,dec):
    wcs=WCS(header,naxis=2); px,py=wcs.world_to_pixel_values(ra,dec); px,py=float(px),float(py)
    yy,xx=np.indices(data.shape[-2:]); scale=np.sqrt(abs(np.linalg.det(wcs.pixel_scale_matrix)))*3600
    dist=np.hypot(xx-px,yy-py)*scale; ann=data[(dist>20)&(dist<45)]; valid=(dist<8)&np.isfinite(data)
    if not np.isfinite(ann).any() or not valid.any(): raise ValueError('No finite central pixels or sky')
    sky=np.nanmedian(ann); cy,cx=np.unravel_index(np.nanargmax(np.where(valid,data,np.nan)),data.shape); world=wcs.pixel_to_world(cx,cy).icrs; origin=SkyCoord(ra,dec,unit='deg'); dx,dy=origin.spherical_offsets_to(SkyCoord(world.ra,world.dec))
    return dict(pixel_scale=scale,sky=float(sky),sky_mad=float(np.nanmedian(abs(ann-sky))*1.4826),peak_minus_sky=float(data[cy,cx]-sky),peak_dx=dx.arcsec,peak_dy=dy.arcsec)


def images():
    rows=[]
    for key,star in sample().iloc[:4].iterrows():
        ra,dec=star.ra,star.dec; atlas=pd.read_csv(OUT/f'{key}_atlas_rows.csv').sort_values('coadd_id').drop_duplicates('band')
        for row in atlas.itertuples():
            tile=row.coadd_id; band=row.band; name=f'{tile}-w{band}-int-3.fits'; url=f'https://irsa.ipac.caltech.edu/ibe/data/wise/allwise/p3am_cdd/{tile[:2]}/{tile[:4]}/{tile}/{name}'
            path=download(IMAGE/f'{key}_w{band}_{name}',url,dict(center=f'{ra},{dec}',size='180arcsec'))
            data,header=fits.getdata(path,header=True); rows.append(dict(target=key,kind='Atlas',band=band,url=url,file=path.name,**measure(data,header,ra,dec)))
        for release,cat,bands in [('allsky','wise_cryo',(1,2,3,4)),('neowiser','neowise',(1,2))]:
            filename=OUT/f'{key}_{cat}.csv'
            if not filename.exists() and cat=='neowise': filename=OUT/f'{key}_neowise_gator.csv'
            if not filename.exists(): continue
            table=pd.read_csv(filename); table['sep']=SkyCoord(ra,dec,unit='deg').separation(SkyCoord(table.ra,table.dec,unit='deg')).arcsec
            obj=table[table.sep<3].sort_values('mjd'); obj.to_csv(OUT/f'{key}_{cat}_lightcurve.csv',index=False)
            if obj.empty: continue
            visits=obj.iloc[[0,-1]].drop_duplicates('scan_id')
            for visit in visits.itertuples():
                scan=visit.scan_id; frame=f'{visit.frame_num:03d}'
                for band in bands:
                    product='4band_p1bm_frm' if release=='allsky' else 'p1bm_frm'
                    name=f'{scan}{frame}-w{band}-int-1b.fits'; url=f'https://irsa.ipac.caltech.edu/ibe/data/wise/{release}/{product}/{scan[-2:]}/{scan}/{frame}/{name}'
                    meta=dict(target=key,kind=release,band=band,mjd=visit.mjd,url=url,file=name)
                    try:
                        path=download(IMAGE/name,url,dict(center=f'{ra},{dec}',size='120arcsec')); data,header=fits.getdata(path,header=True)
                        meta.update(measure(data,header,ra,dec));meta['status']='ok'
                    except Exception as exc:meta.update(status='error',error=str(exc))
                    rows.append(meta)
        for band in (1,2,3,4):
            path=OUT/f'{key}_unwise_w{band}.tar.gz'
            if path.exists():
                with tarfile.open(path) as bundle:
                    name=next(member for member in bundle.getnames() if member.endswith('.fits'));data,header=fits.getdata(io.BytesIO(bundle.extractfile(name).read()),header=True)
                rows.append(dict(target=key,kind='unWISE',band=band,file=name,**measure(data,header,ra,dec)))
        pd.DataFrame(rows).to_csv(OUT/'image_checks.csv',index=False)


if __name__=='__main__':
    if 'images' not in sys.argv: bricks()
    if 'bricks' not in sys.argv: images()
