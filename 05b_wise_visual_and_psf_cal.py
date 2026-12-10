"""Atlas cutouts at F. Cyan marks the epoch-corrected stellar prior, not a fitted position."""
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from astropy.io import fits
from astropy.wcs import WCS

ROOT=Path(__file__).resolve().parent

def main():
    field=pd.read_csv(ROOT/'catalogs/stage1/F_psf_summary.csv'); star=pd.read_csv(ROOT/'catalogs/hephaistos_gaia_dr4.csv').query("label=='F'").iloc[0]
    fig,axes=plt.subplots(1,4,figsize=(12,3.4),layout='constrained')
    for row,ax in zip(field.itertuples(),axes):
        image,hdr=fits.getdata(next((ROOT/'cutouts_wise').glob(f'F_w{row.band}_*.fits')),header=True); wcs=WCS(hdr)
        ra=star.ra+(row.epoch-star.ref_epoch)*star.pmra/3.6e6/np.cos(np.deg2rad(star.dec));dec=star.dec+(row.epoch-star.ref_epoch)*star.pmdec/3.6e6
        px,py=np.array(wcs.world_to_pixel_values(ra,dec),float);cx,cy=np.rint([px,py]).astype(int); stamp=image[cy-20:cy+21,cx-20:cx+21]
        ax.imshow(stamp,origin='lower',cmap='gray',vmin=np.nanpercentile(stamp,6),vmax=np.nanpercentile(stamp,99));ax.plot(px-cx+20,py-cy+20,marker='+',ms=11,color='cyan')
        for cra,cdec in [(78.444805,-25.184464),(78.445614,-25.188683),(78.444466,-25.188434)]:
            xx,yy=wcs.world_to_pixel_values(cra,cdec);ax.plot(xx-cx+20,yy-cy+20,marker='o',mfc='none',color='#fd9c53')
        ax.set_title(f'W{row.band}: {row.fwhm_minor:.1f} × {row.fwhm_major:.1f} arcsec');ax.set_axis_off()
    fig.suptitle('F: Atlas images and tested priors (not identifications)');fig.savefig(ROOT/'scratch/f_allwise_panels.png',dpi=145);plt.close(fig)

if __name__=='__main__': main()
