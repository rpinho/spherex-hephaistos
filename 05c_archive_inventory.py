"""Read-only, position-specific Stage 1 archive queries. Errors are not non-detections."""
import csv
import io
import json
import re
import sys
from datetime import datetime, timezone
from pathlib import Path

import pandas as pd
import requests
from astropy.io import ascii, fits
from astropy.table import Table

ROOT = Path(__file__).resolve().parent
OUT = ROOT/'catalogs'/'stage1'
OUT.mkdir(exist_ok=True)
IR = 'https://irsa.ipac.caltech.edu/TAP/sync'
DL = 'https://datalab.noirlab.edu/tap/sync'
CAS = 'https://casda.csiro.au/casda_vo_tools/tap/sync'
VIZ = 'https://tapvizier.cds.unistra.fr/TAPVizieR/tap/sync'
SESSION = requests.Session()


def primary_tasks():
    yield 'WISE','product_schema',IR,"SELECT table_name,description FROM tap_schema.tables WHERE table_name LIKE '%p3al_ep%' OR table_name IN ('allwise_p3am_cdd','allwise_p3as_mep','allsky_4band_p1bs_psd','neowiser_p1bs_psd')"
    for name,url,table in [('allwise',IR,'allwise_p3as_psd'),('ned','https://ned.ipac.caltech.edu/tap/sync','NEDTAP.objdir')]:
        yield 'IRAS16329',name,url,f"SELECT * FROM {table} WHERE 1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',246.8368449,82.7607835,0.0028))"
    stars = pd.read_csv(ROOT/'catalogs/hephaistos_gaia_dr4.csv').set_index('label')
    stars.loc['NegCtrl_09', ['ra','dec']] = pd.read_csv(ROOT/'negative_controls.csv').iloc[8][['ra','dec']].values
    for key, star in stars.iterrows():
        ra, dec = star.ra, star.dec
        point = f"POINT('ICRS',{ra},{dec})"
        def cone(table, radius=20, coords=('ra','dec'), cols='*'):
            return f"SELECT {cols} FROM {table} WHERE 1=CONTAINS(POINT('ICRS',{','.join(coords)}),CIRCLE('ICRS',{ra},{dec},{radius/3600}))"
        def footprint(table, extra='', cols='*'):
            return f'SELECT {cols} FROM {table} WHERE 1=CONTAINS({point},s_region) {extra}'
        if key!='NegCtrl_09':
            yield key,'allwise',IR,cone('allwise_p3as_psd',120)
        if key=='A' or key in 'FHIJ':
            for name,table in [('racs_low2','racs_low2_v02'),('racs_mid','racs_mid_sources_v01'),('racs_high','racs_high_sources_v01')]:
                yield key,name,CAS,cone('AS110.'+table,30)
        if key=='A':
            yield key,'racs_epochs',CAS,"SELECT DISTINCT target_name,obs_id,t_min,t_max,em_min,em_max FROM ivoa.obscore WHERE target_name IN ('RACS_1240-25','RACS_1236-28')"
        if key in ('D','F','H','I','J'):
            request={'service':'Mast.Caom.Filtered.Position','format':'json','params':{'columns':'COUNT_BIG(*)','filters':[{'paramName':'obs_collection','values':['JWST']}],'position':f'{ra}, {dec}, {10/3600}'}}
            yield key,'mast_position_count','https://mast.stsci.edu/api/v0/invoke',{'request':json.dumps(request)}
            yield key,'mast_pointed_count','https://mast.stsci.edu/vo-tap/api/v0.1/caom/sync',f"SELECT COUNT(*) AS matches FROM ivoa.obscore WHERE obs_collection='JWST' AND s_ra BETWEEN {ra-.6} AND {ra+.6} AND s_dec BETWEEN {dec-.5} AND {dec+.5}"
            yield key,'mast_local_overlap','https://mast.stsci.edu/vo-tap/api/v0.1/caom/sync',f"SELECT COUNT(*) AS matches FROM ivoa.obscore WHERE obs_collection='JWST' AND s_ra BETWEEN {ra-.6} AND {ra+.6} AND s_dec BETWEEN {dec-.5} AND {dec+.5} AND 1=CONTAINS({point},s_region)"
            for name,table in [('hsa_photo','mv_v_v_hsa_esasky_photo_fdw_fdw'),('hsa_spectra','mv_v_v_hsa_esasky_spectra_fdw_fdw'),('spitzer_irac','mv_spitzer_irac_fdw'),('jwst_footprints','mv_v_jwst_obs_fdw')]:
                yield key,name,'https://sky.esa.int/esasky-tap/tap/sync',f'SELECT * FROM observations.{table} WHERE 1=CONTAINS({point},fov)'
            yield key,'spitzer_aors','https://heasarc.gsfc.nasa.gov/xamin/vo/tap/sync',cone('spitzmastr',600)
        if key not in ('F','H','I','J','NegCtrl_09'): continue
        yield key,'tractor',DL,cone('ls_dr10.tractor',25)
        if key=='NegCtrl_09': continue
        for name,table,radius in [('iras_fsc','irasfsc',120),('msx','msxc6',40),('spitzer_irs','irs_enhv211',45),('pacs70','ppsc_70',30),('pacs100','ppsc_100',30),('pacs160','ppsc_160',40)]:
            yield key,name,IR,cone(table,radius)
        yield key,'iso_spectra','https://sky.esa.int/esasky-tap/tap/sync',f'SELECT * FROM observations.mv_iso_spectra_fdw WHERE 1=CONTAINS({point},fov)'
        yield key,'sha','https://sha.ipac.caltech.edu/applications/Spitzer/SHA/servlet/DataService',dict(RA=ra,DEC=dec,SIZE=.02,VERB=3,DATASET='ivo://irsa.ipac.spitzer.level2')
        yield key,'unwise_irsa',IR,cone('unwise_2019',25)
        yield key,'bright_halo',IR,cone('allwise_p3as_psd',900,cols='designation,ra,dec,w1mpro,w2mpro,w3mpro,w4mpro,cc_flags')+' AND (w1mpro<8 OR w2mpro<7 OR w3mpro<4 OR w4mpro<1)'
        yield key,'racs_dr1',CAS,cone('AS110.racs_dr1_sources_galacticcut_v2021_08_v02',40)
        yield key,'neowise_gator','https://irsa.ipac.caltech.edu/cgi-bin/Gator/nph-query',dict(catalog='neowiser_p1bs_psd',spatial='Cone',objstr=f'{ra} {dec}',radius=8,radunits='arcsec',outfmt=1,selcols='ra,dec,scan_id,frame_num,mjd,w1mpro,w1sigmpro,w2mpro,w2sigmpro,w1snr,w2snr,cc_flags,qual_frame,qi_fact,saa_sep,moon_masked')
        yield key,'jwst_pointing','https://mast.stsci.edu/vo-tap/api/v0.1/caom/sync',f"SELECT obs_collection,obs_id,instrument_name,s_ra,s_dec,t_min,t_max FROM ivoa.obscore WHERE obs_collection='JWST' AND s_ra BETWEEN {ra-.6} AND {ra+.6} AND s_dec BETWEEN {dec-.5} AND {dec+.5}"
        if key=='F':
            yield key,'field',IR,cone('allwise_p3as_psd',2700,cols='designation,ra,dec,cc_flags,ext_flg,nb,'+','.join(f'w{band}{item}' for band in range(1,5) for item in ('snr','sat','mpro')))
        for name,table,coords in [('unwise','unwise_dr1.object',('ra','dec')),('nsc','nsc_dr2.object',('ra','dec')),('vhs','vhs_dr5.vhs_cat_v3',('ra2000','dec2000')),('vmc','vmc_dr7.source',('ra','dec')),('desi','desi_dr1.zpix',('mean_fiber_ra','mean_fiber_dec')),('sdss','sdss_dr17.specobj',('ra','dec'))]:
            yield key,name,DL,cone(table,20,coords)
        for name,table,radius in [('allwise_mep','allwise_p3as_mep',8),('wise_cryo','allsky_4band_p1bs_psd',10),('neowise','neowiser_p1bs_psd',8),('catwise','catwise_2020',25),('akari_irc','akari_irc',40),('akari_fis','akari_fis',90),('iras','iraspsc',120),('seip','slphotdr4',25)]:
            yield key,name,IR,cone(table,radius)
        for name,table,coords,radius in [('viking','II/343/viking2',('RAJ2000','DEJ2000'),20),('erass1','J/A+A/682/A34/erass1-m',('RAJ2000','DEJ2000'),45),('vlass','J/ApJS/255/30/comp',('RAJ2000','DEJ2000'),30),('racs_low','J/PASA/38/58/catalog',('RAJ2000','DEJ2000'),30),('first','VIII/92/first14',('RAJ2000','DEJ2000'),30),('nvss','VIII/65/nvss',('RAJ2000','DEJ2000'),60),('tgss','J/A+A/598/A78/table3',('RAJ2000','DEJ2000'),60),('gleam','VIII/100/gleamegc',('RAJ2000','DEJ2000'),120),('6df','VII/259/6dfgs',('RAJ2000','DEJ2000'),30)]:
            yield key,name,'https://vizier.cfa.harvard.edu/viz-bin/asu-tsv',{'-source':table,'-c':f'{ra} {dec}','-c.rs':radius,'-out.max':1000,'-out.all':1}
        yield key,'simbad','https://simbad.cfa.harvard.edu/simbad/sim-tap/sync',cone('basic',25,cols='main_id,ra,dec,otype,rvz_redshift')
        yield key,'ned','https://ned.ipac.caltech.edu/tap/sync',cone('NEDTAP.objdir',25)
        yield key,'alma','https://almascience.nrao.edu/tap/sync',footprint('ivoa.obscore',cols='obs_id,proposal_id,band_list,s_ra,s_dec,t_min,t_max')
        yield key,'jwst','https://mast.stsci.edu/vo-tap/api/v0.1/caom/sync',footprint('ivoa.obscore',"AND obs_collection='JWST'",'obs_collection,obs_id,instrument_name,t_min,t_max')
        for mission in ['Spitzer','Herschel']:
            yield key,mission.lower(),IR,footprint('ivoa.obscore',f"AND facility_name='{mission}'",'distinct obs_collection,instrument_name,obs_id,em_min,em_max')
        for name in ['servs','swire','glimpse','seip']:
            yield key,name+'_images',IR,footprint('spitzer.'+name+'_images').replace('s_region','poly')
        for survey in ('planck','iras'):
            hips = {'planck':'CDS/P/PLANCK/R3/HFI857','iras':'ov-gso/P/IRIS/4'}[survey]
            yield key,survey+'_cirrus','https://alasky.cds.unistra.fr/hips-image-services/hips2fits',dict(hips=hips,width=96,height=96,fov=1,ra=ra,dec=dec,projection='TAN',format='fits')
        yield key,'atlas_rows','https://irsa.ipac.caltech.edu/ibe/search/wise/allwise/p3am_cdd',dict(POS=f'{ra},{dec}',INTERSECT='CENTER')
        for band in (1,2,3,4):
            yield key,f'unwise_w{band}','https://www.unwise.me/cutout_fits',dict(version='allwise',ra=ra,dec=dec,size=64,bands=band,file_img_m='on')


def tasks():
    compact={'nsc':'id,ra,dec,nphot','vmc':'ra,dec','tractor':'ls_id,type,ra,dec,fitbits,fracflux_w1,fracflux_w2,fracflux_w3,fracflux_w4,flux_w1,flux_w2,flux_w3,flux_w4,flux_ivar_w1,flux_ivar_w2,flux_ivar_w3,flux_ivar_w4','sdss':'ra,dec,z','unwise':'ra,dec'}
    for key,name,url,query in primary_tasks():
        yield key,name,url,query
        if key in ('J','NegCtrl_09') and name in compact:
            yield key,name+'_compact',url,query.replace('SELECT *','SELECT '+compact[name])


def fetch(key, name, url, query):
    if url==DL:
        query=re.sub(r"1=CONTAINS\(POINT\('ICRS',([^)]*)\),CIRCLE\('ICRS',([^)]*)\)\)",r"q3c_radial_query(\1,\2)='t'",query)
    stem = OUT/f'{key}_{name}'
    log = stem.with_suffix('.json')
    if log.exists() and json.loads(log.read_text())['status']=='ok': return
    meta = dict(target=key,archive=name,url=url,query=query,utc=datetime.now(timezone.utc).isoformat())
    try:
        params = dict(REQUEST='doQuery', LANG='ADQL', FORMAT='csv', MAXREC=100000, QUERY=query) if isinstance(query,str) else query
        if name in ('mast_pointed_count','mast_local_overlap','jwst_pointing','spitzer_aors'): params['FORMAT']='votable'
        res = SESSION.get(url,params=params,timeout=(7,160 if name in ('field','neowise','neowise_gator','mast_position_count') else 35))
        if not res.ok: raise ValueError(f'HTTP {res.status_code}: {res.text[-650:]}')
        if res.content[:6]==b'SIMPLE':
            image = fits.open(io.BytesIO(res.content)); meta['shape']=list(image[0].data.shape); image.close(); path=stem.with_suffix('.fits'); path.write_bytes(res.content)
        elif res.content.startswith(b'\x1f\x8b'):
            import tarfile
            with tarfile.open(fileobj=io.BytesIO(res.content)) as bundle: meta['members']=bundle.getnames(); assert any('.fits' in n for n in meta['members'])
            path=stem.with_suffix('.tar.gz'); path.write_bytes(res.content)
        else:
            text=res.text.strip(); path=stem.with_suffix('.csv')
            if name=='mast_position_count':
                payload=res.json()
                if payload.get('status')!='COMPLETE': raise ValueError(str(payload)[:800])
                value,=payload['data'][0].values(); meta['matches']=int(value); text=f'matches\n{int(value)}\n'
            if name in ('mast_pointed_count','mast_local_overlap','jwst_pointing','spitzer_aors'):
                if re.search('value="ERROR"',text) or '<TABLE' not in text: raise ValueError(text[-1000:])
                stem.with_suffix('.vot').write_bytes(res.content)
                vot=Table.read(io.BytesIO(res.content),format='votable'); arr=vot.to_pandas()
                if name in ('mast_pointed_count','mast_local_overlap'): meta['matches']=int(arr.iloc[0,0])
                text=arr.to_csv(index=False)
            if name=='atlas_rows': text=ascii.read(text,format='ipac').to_pandas().to_csv(index=False)
            if name=='sha': text=ascii.read(text,format='ipac').to_pandas().to_csv(index=False)
            if name=='neowise_gator': text=ascii.read(text,format='ipac').to_pandas().to_csv(index=False)
            if 'asu-tsv' in url:
                if '#INFO\tError' in text or '#Column' not in text: raise ValueError(text[-600:])
                stem.with_suffix('.tsv').write_text(text+'\n')
                names=[line.split('\t')[1] for line in text.splitlines() if line.startswith('#Column\t')]
                data=[line.split('\t') for line in text.splitlines() if line.strip() and not line.startswith('#')]
                buf=io.StringIO(); writer=csv.writer(buf); writer.writerow(data[0] if data else names)
                for row in data[3:]: writer.writerow([val.strip() for val in row])
                text=buf.getvalue()
            lines=csv.reader(io.StringIO(text)); header=next(lines)
            if (len(header)<2 and name not in ('mast_pointed_count','mast_position_count','mast_local_overlap')) or '<' in header[0] or text.startswith(('ERROR','<!','<?','Usage:')): raise ValueError(text[:1300])
            count=sum(1 for row in lines if row); meta['rows']=count
            if count==100000: raise ValueError('MAXREC reached')
            path.write_text(text.rstrip()+'\n')
        meta.update(status='ok',file=str(path.relative_to(ROOT)))
    except Exception as exc:
        meta.update(status='error',error=f'{type(exc).__name__}: {exc}'[:800]); print(key,name,str(exc)[:180],flush=True)
    if log.exists():
        with (OUT/'superseded_requests.jsonl').open('a') as stream: stream.write(json.dumps(json.loads(log.read_text()))+'\n')
    log.write_text(json.dumps(meta,indent=2)+'\n')


if __name__=='__main__':
    for job in tasks():
        if not sys.argv[1:] or job[1] in sys.argv[1:]: fetch(*job)
    pd.DataFrame([json.loads(path.read_text()) for path in sorted(OUT.glob('*.json')) if 'status' in json.loads(path.read_text())]).to_csv(OUT/'inventory.csv',index=False)
