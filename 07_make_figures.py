"""Data-driven SPHEREx SED and control figures. --check re-renders both PNGs."""
import io
import sys
from pathlib import Path
from importlib.machinery import SourceFileLoader

import matplotlib
matplotlib.use('Agg')
from matplotlib.lines import Line2D
import matplotlib.pyplot as plt
from matplotlib.ticker import FuncFormatter, LogLocator, NullLocator
import numpy as np
import pandas as pd

ROOT=Path(__file__).resolve().parent
OUT=ROOT/'catalogs/stage1'
diag=SourceFileLoader('diag',str(ROOT/'06_empirical_templates_and_diagnostics.py')).load_module()


def write(path,content,check):
    if check:
        if path.read_bytes()!=content: raise AssertionError(f'Stale {path.name}')
    else: path.write_bytes(content)


def finish(fig,name,check):
    buf=io.BytesIO(); fig.savefig(buf,format='png',dpi=145,bbox_inches='tight',facecolor='white');plt.close(fig)
    write(ROOT/name,buf.getvalue(),check)


def render(check=False):
    master=pd.read_csv(ROOT/'master_summary_table.csv').set_index('key'); grid=diag.cm.load_btsettl_grid()
    wise=pd.read_csv(ROOT/'catalogs/hephaistos_allwise.csv').set_index('target_label')
    fig,axes=plt.subplots(2,5,figsize=(16,6.6),sharex=True,layout='constrained'); points=[]
    for key,ax in zip('ABCDEFGHIJ',axes.flat):
        spec=pd.read_csv(ROOT/f'spectra/{key}_btfit.csv'); av=diag.fit_btsettl_with_av(spec,grid); w=wise.loc[key]; row=master.loc[key]
        assert row.av_teff==av['teff'] and row.av_bt==av['av']
        flux=spec.flux_uJy; err=spec.flux_err_uJy
        ax.errorbar(spec.lambda_um,flux,yerr=err,fmt='.',ms=2,color='#246486',alpha=.65,lw=.6,label='SPHEREx')
        ax.plot(spec.lambda_um,spec.bt_pred_uJy,color='#bc6235',lw=1.1,label='BT, Av=0')
        ax.plot(spec.lambda_um,av['pred'],color='#38383c',lw=1,ls='--',label='BT, Av fitted')
        for index,record in spec.iterrows():points.append(dict(key=key,series='SPHEREx',um=record.lambda_um,flux=record.flux_uJy,err=record.flux_err_uJy,bt_zero=record.bt_pred_uJy,bt_av=av['pred'][index]))
        for band,lam,zp in [(3,12,31.674),(4,22,8.363)]:
            val=zp*1e6*10**(-.4*w[f'w{band}mpro']); sigma=val*.4*np.log(10)*w[f'w{band}sigmpro'];ax.errorbar(lam,val,yerr=sigma,fmt='D',ms=4,color='#ab3c53',label='WISE beam' if band==3 else None);points.append(dict(key=key,series=f'W{band}',um=lam,flux=val,err=sigma))
        ax.set(xscale='log',yscale='log',xlim=(.65,28),title=f'{key}   |   {av["teff"]} K, Av={av["av"]:.2f}'); ax.grid(alpha=.2);ax.set_xticks([1,2,5,12,22],['1','2','5','12','22']);ax.xaxis.set_minor_locator(NullLocator())
        ax.yaxis.set_major_locator(LogLocator(base=10.0,subs=(1.0,2.0,5.0),numticks=8))
        ax.yaxis.set_major_formatter(FuncFormatter(lambda y,_: f'{int(round(y))}' if y>=1 else f'{y:g}'))
        ax.yaxis.set_minor_locator(NullLocator()); ax.tick_params(axis='y',labelsize=8)
    axes[0,0].legend(fontsize=7);fig.supxlabel('Wavelength (µm)');fig.supylabel('Flux density (µJy)');fig.suptitle('The measured stellar spectrum ends before W3 and W4',fontsize=16)
    write(OUT/'fig1_points.csv',pd.DataFrame(points).to_csv(index=False).encode(),check); finish(fig,'fig1_hephaistos_spherex_seds.png',check)
    keys=list(master.index); fig,axes=plt.subplots(3,1,figsize=(14,9.2),sharex=True,layout='constrained'); columns=[('d56_23_sig','d56_23_sig_floor50'),('res46_sig_pos','res46_pk_snr','df2_sig'),('av_d6_sig','emp_d6_sig','pah_sig')]; captions=[('D56-D23 statistical','with 50 mas floor'),('D46 position score','signed peak S/N','06b scan score'),('BT Av-fit D6','empirical D6','PAH scan peak')]; colors=['#1f77b4','#ff7f0e','#2ca02c']; figdata=[]
    for p_idx,(ax,fields,names) in enumerate(zip(axes,columns,captions)):
        ax.axhline(0,color='#888888',lw=.6);ax.axvspan(9.5,19.5,color='#e8eff4',zorder=0)
        for order,(field,label) in enumerate(zip(fields,names)):
            series=master[field];shift=(order-(len(fields)-1)/2)*.20; xvals=np.arange(len(keys))+shift; col=colors[order]; mk=['o','s','^'][order]
            if p_idx==1:
                bcol='df2_boundary' if field=='df2_sig' else 'D46_resid_boundary'
                clipped=master[bcol].fillna(False).astype(bool).to_numpy()
                ax.scatter(xvals[~clipped],series.to_numpy()[~clipped],label=label,s=26,marker=mk,color=col)
                if clipped.any(): ax.scatter(xvals[clipped],series.to_numpy()[clipped],s=28,marker=mk,facecolors='none',edgecolors=col,linewidths=1.3)
            else:
                ax.scatter(xvals,series,label=label,s=26,marker=mk,color=col)
            for key in keys:figdata.append(dict(key=key,metric=field,value=series[key]))
        ax.set_ylabel('Diagnostic score')
        if p_idx==1:
            handles,labels=ax.get_legend_handles_labels()
            handles.append(Line2D([],[],marker='o',linestyle='None',markerfacecolor='none',markeredgecolor='#444444',markeredgewidth=1.3,markersize=5.5))
            labels.append('clipped to scan boundary')
            ax.legend(handles,labels,loc='upper left',bbox_to_anchor=(1,1),fontsize=8)
        else:
            ax.legend(loc='upper left',bbox_to_anchor=(1,1),fontsize=8)
        ax.grid(axis='y',alpha=.25)
    axes[1].set_yscale('symlog',linthresh=25,linscale=2);axes[1].set_ylim(-28,280);axes[1].set_yticks([-20,0,20,60,160],['−20','0','20','60','160']);axes[1].yaxis.set_minor_locator(NullLocator())
    tick_labels=['PAH_IRAS16329 (unreliable)' if key=='PosCtrl_PAH_IRAS16329' else key.replace('NegCtrl_','N').replace('PosCtrl_','') for key in keys]
    axes[-1].set_xticks(range(len(keys)),tick_labels,rotation=42,ha='right');fig.suptitle('Candidates and controls on the same diagnostic scales\nShading: all negative controls. Open markers (middle): boundary-clipped. Blank (top): unavailable or clipped.',fontsize=13)
    write(OUT/'fig2_points.csv',pd.DataFrame(figdata).to_csv(index=False).encode(),check);finish(fig,'fig2_controls_and_offsets.png',check)


if __name__=='__main__': render('--check' in sys.argv)
