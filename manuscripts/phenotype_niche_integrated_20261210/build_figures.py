"""Aggregate-only figures for manuscript R3/R4, 2026-12-10.
Usage: python build_figures.py --archive-dir /mnt/data --output-dir ./figures
No fitting or raw observation identifiers. Source archive hashes are mandatory.
"""
import argparse, hashlib, zipfile
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

SOURCES = {
    'A': (16363638749,'ccac0c789d45929a450bc61c9acae19c936fd1442e47b3db16981947a3472e0f'),
    'B': (16362914964,'73d9c9b1bf14fc9b680a849d3caa2f531ef8a1a82649720564958d5c7091ffb3'),
    'C': (16369150226,'ac6a6d5b601f0956d17a3cb61cfa12029a34cd22532f2f978f629e66d717d6dc'),
    'D1': (16369897679,'babc3757649f075fe21f65f9022076b9c48c01aa2e9fb2135d5c1ff6c7219143'),
    'D2': (16371593941,'31259adcf4b643d64f19977f2ebaabaab74bfb6a48e1eeac93b2f99b4355d116'),
}
SPECIES=['Cirsium arvense','Cirsium vulgare']
SHORT=['C. arvense','C. vulgare']
COL=['#225C87','#AA5728']
ENV=['annual3','flowering3','trait3']
ENVLABEL=['Annual\nclimate','Seasonal\nclimate','Floral\nphenotype']

def read(root,key,file):
    i,digest=SOURCES[key]
    p=root/f'github-actions-artifact-{i}.zip'
    assert hashlib.sha256(p.read_bytes()).hexdigest()==digest, p
    with zipfile.ZipFile(p) as z:
        assert z.testzip() is None
        return pd.read_csv(z.open(file),keep_default_na=False,dtype={'region':str,'continent':str})

def finish(fig,out,stem):
    fig.savefig(out/(stem+'.svg'),bbox_inches='tight')
    fig.savefig(out/(stem+'.png'),dpi=220,bbox_inches='tight')
    plt.close(fig)

def tag(ax,s,title):
    ax.set_title(f'{s}  {title}',loc='left',fontweight='bold',fontsize=10,pad=9)

def main():
    ap=argparse.ArgumentParser();ap.add_argument('--archive-dir',type=Path,required=True);ap.add_argument('--output-dir',type=Path,required=True);args=ap.parse_args();root,out=args.archive_dir,args.output_dir;out.mkdir(parents=True,exist_ok=True)
    a=read(root,'A','paired_space_contrasts.csv');b=read(root,'B','variance.csv');c=read(root,'C','comparison.csv');d=read(root,'D1','comparisons.csv');e=read(root,'D2','gains.csv')
    pool=a[(a.comparison=='introduced_vs_native')&(a.scale=='all')].copy();assert len(pool)==6
    reg=a[(a.scale=='TDWG3')&(a.complete_weights==3)&a.weight.isin(['record','depth16'])].copy();assert len(reg)==402
    assert (reg.groupby(['species','comparison','weight']).size().sort_index().to_numpy()==np.array([50,50,40,40,74,74,37,37])).all()
    assert ((reg[reg.comparison=='introduced_vs_native'].trait3>reg[reg.comparison=='introduced_vs_native'].annual3)&(reg[reg.comparison=='introduced_vs_native'].trait3>reg[reg.comparison=='introduced_vs_native'].flowering3)).all()
    pool.to_csv(out/'figure4_pooled.csv',index=False);reg.to_csv(out/'figure4_regional.csv',index=False)
    plt.rcParams.update({'font.family':'DejaVu Sans','font.size':9,'axes.spines.top':False,'axes.spines.right':False,'svg.fonttype':'none','axes.labelsize':9,'xtick.labelsize':8,'ytick.labelsize':8})
    fig=plt.figure(figsize=(10.1,7.0),layout='constrained');gs=fig.add_gridspec(2,2,height_ratios=[.8,1.1]);ax=fig.add_subplot(gs[0,:]);tag(ax,'a','Whole-range overlap of unselected observations')
    for j,sp in enumerate(SPECIES):
        q=pool[pool.species==sp].set_index('weight');x=np.arange(3)+(j-.5)*.24
        ax.plot(x,q.loc['record',ENV],color=COL[j],marker='o',lw=1.6,label=SHORT[j])
        ax.scatter(x,q.loc['observer',ENV],s=39,facecolors='white',edgecolors=COL[j],marker='o',zorder=3)
        ax.scatter(x,q.loc['depth16',ENV],s=36,color=COL[j],marker='x',zorder=3)
    ax.set(xticks=range(3),xticklabels=ENVLABEL,ylim=(0,1.04),ylabel='Density overlap');ax.set_xlim(-.45,2.45);ax.grid(axis='y',alpha=.18)
    leg=[Line2D([0],[0],color=COL[j],marker='o',label=SHORT[j]) for j in range(2)]+[Line2D([0],[0],color='.3',marker='o',markerfacecolor='.3',ls='none',label='Records'),Line2D([0],[0],color='.3',marker='o',markerfacecolor='white',ls='none',label='Observers'),Line2D([0],[0],color='.3',marker='x',ls='none',label='16 observers / arm')];ax.legend(handles=leg,ncol=3,frameon=False,loc='lower right',fontsize=8)
    for j,sp in enumerate(SPECIES):
        ax=fig.add_subplot(gs[1,j]);tag(ax,'bc'[j],SHORT[j]+': regional comparisons');q=reg[(reg.species==sp)&(reg.weight=='depth16')]
        ax.plot([0,1],[0,1],ls='--',color='.55',lw=.9)
        for comp,marker,color,label in [('native_leave_region_out','o','#777777','Native leave-out'),('introduced_vs_native','^',COL[j],'Introduced')]:
            g=q[q.comparison==comp];ax.scatter(g.annual3,g.trait3,marker=marker,facecolors='none' if marker=='o' else color,edgecolors=color,s=29,alpha=.76,label=f'{label} (n={len(g)})')
        ax.set(xlim=(0,1),ylim=(0,1),xlabel='Annual climate overlap',ylabel='Floral phenotype overlap');ax.set_aspect('equal',adjustable='box');ax.legend(loc='lower right',frameon=False,fontsize=8)
    fig.suptitle('Figure 4 | Floral repertoires across climatic displacement',fontsize=13,fontweight='bold');finish(fig,out,'FIGURE_4_R3')
    vb=b[(b.scope=='all')&(b.axis=='trace')&(b.subset=='chroma+angle+outline')&(b.domain=='annual5')].copy();assert len(vb)==8
    cp=c[(c.scale=='all')&(c.comparison=='introduced_vs_native')&(c.domain=='annual3')].copy();assert len(cp)==6
    dp=d[(d.scale=='all')&(d.comparison=='introduced_vs_native')&(d.status=='descriptive')].copy();assert len(dp)==8
    for col in ['background_standardized_TV','background_and_trait_standardized_TV']:
        dp[col]=pd.to_numeric(dp[col],errors='raise')
    gp=e[(e.fold==-1)&(e.roster=='all_models_common')&(e.reference=='U_N')&e.model.isin(['M_N','M_R','U_I'])].copy();assert len(gp)==24
    vb.to_csv(out/'figure5_variance.csv',index=False);cp.to_csv(out/'figure5_composition.csv',index=False);dp.to_csv(out/'figure5_background.csv',index=False);gp.to_csv(out/'figure5_sdm.csv',index=False)
    fig,axs=plt.subplots(2,2,figsize=(10.2,7.5),layout='constrained');ax=axs[0,0];tag(ax,'a','Annual climate covariance trace');q=vb[vb.weight=='record']
    xpos=[];lab=[]
    for j,sp in enumerate(SPECIES):
        for k,r in enumerate(['native','introduced']):
            x=j*3+k;z=q[(q.species==sp)&(q.range_state==r)].iloc[0];ax.bar(x,z['within'],color=COL[j],alpha=.84,width=.76);ax.bar(x,z['between'],bottom=z['within'],color='#D4D7DB',edgecolor='.3',linewidth=.4,width=.76);ax.text(x,z['total']+.23,f"{100*z['between_fraction']:.2f}%",ha='center',fontsize=8);xpos.append(x);lab.append('N' if k==0 else 'I')
    ax.set(xticks=xpos,xticklabels=lab,ylim=(0,14.9),ylabel='Standardized variance trace');ax.text(.5,-.13,SHORT[0],transform=ax.get_xaxis_transform(),ha='center',fontsize=8);ax.text(3.5,-.13,SHORT[1],transform=ax.get_xaxis_transform(),ha='center',fontsize=8);ax.text(.02,.96,'Labels: between-neighbourhood fraction',transform=ax.transAxes,va='top',fontsize=8);ax.grid(axis='y',alpha=.18)
    ax=axs[0,1];tag(ax,'b','Annual climate dissimilarity (TV)')
    steps=['Raw','Common\nphenotype','Common\nbackground','Both\nstandardized']
    for j,sp in enumerate(SPECIES):
        cc=cp[(cp.species==sp)&(cp.weight=='record')].iloc[0];dd=dp[(dp.species==sp)&(dp.weight=='record')&(dp.background=='buffer200km')].iloc[0];vals=[cc.raw_TV,cc.matched_TV,dd.background_standardized_TV,dd.background_and_trait_standardized_TV];x=np.arange(4)+(j-.5)*.18;ax.scatter(x,vals,color=COL[j],s=48,label=SHORT[j]);ax.plot(x[:2],vals[:2],color=COL[j],lw=1.4);ax.plot(x[2:],vals[2:],color=COL[j],lw=1.4)
    ax.set(xticks=np.arange(4),xticklabels=steps,ylim=(0,1),ylabel='TV');ax.legend(frameon=False,fontsize=8,loc='lower left');ax.grid(axis='y',alpha=.18)
    for ax,letter,modelset,title in [(axs[1,0],'c',['M_N','M_R'],'Phenotype mixtures'),(axs[1,1],'d',['U_I'],'Recipient unmarked calibration')]:
        tag(ax,letter,title);ax.axvline(0,color='.35',ls='--',lw=.9)
        ys=[];labels=[]
        for j,sp in enumerate(SPECIES):
            for k,bg in enumerate(['area_WCVP','nonfocal_observer_proxy']):
                base=3-(j*2+k);ys.append(base);labels.append(('CA' if j==0 else 'CV')+' · '+('area' if k==0 else 'proxy'))
                for l,model in enumerate(modelset):
                    for ww,mark in [('record','o'),('observer','s')]:
                        z=gp[(gp.species==sp)&(gp.background==bg)&(gp.weight==ww)&(gp.model==model)].iloc[0];yy=base+((l-.5)*.22 if len(modelset)==2 else 0.)+(.045 if ww=='record' else -.045);ax.scatter(z.gain,yy,s=44,marker=mark,edgecolors=COL[j],facecolors=COL[j] if model!='M_R' else 'white',zorder=3)
        ax.set(yticks=ys,yticklabels=labels,ylim=(-.45,3.45),xlabel='Gain over native unmarked model\n(mean log relative density)');ax.grid(axis='x',alpha=.18)
        if letter=='c':
            ax.set_xlim(-.009,.032);handles=[Line2D([0],[0],marker='o',color='.3',ls='none',label='Native mixture'),Line2D([0],[0],marker='o',color='.3',markerfacecolor='white',ls='none',label='Recipient mark weights'),Line2D([0],[0],marker='s',color='.3',ls='none',label='Observer weights'),Line2D([0],[0],marker='o',color='.3',ls='none',label='Record weights')];ax.legend(handles=handles,fontsize=7,loc='lower right',frameon=False)
        else:
            ax.set_xlim(-.30,.75)
    fig.suptitle('Figure 5 | Climatic displacement after composition and availability standardization',fontsize=12.3,fontweight='bold');finish(fig,out,'FIGURE_5_R4')
    print('Verified all source ZIPs; figure rows:',len(pool),len(reg),len(vb),len(cp),len(dp),len(gp))

if __name__=='__main__':main()
