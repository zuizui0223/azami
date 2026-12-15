"""Render PR330 aggregate sensitivity figure from the validated CSV bundle."""
from zipfile import ZipFile
import sys
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

def draw(path,dest):
    with ZipFile(path) as z:
        tabs=[pd.read_csv(z.open(s+'.csv')) for s in ['arvense','vulgare']]
    plt.rcParams.update({'svg.fonttype':'none','svg.hashsalt':'azami330','font.size':10})
    fig,axes=plt.subplots(2,2,figsize=(11,7.4),height_ratios=[1,2.45])
    for j,d in enumerate(tabs):
        d=d[(d.region=='I001') & (d['mode']=='background_PC2') & (d.rain<3)]
        for row,metric in enumerate(['interaction_pp','volume_pct']):
            ax=axes[row,j]
            sub=d[d.temp.eq(3) if row==0 else d.temp.lt(3)].sort_values(['temp','rain'],ascending=[False,True])
            labels=[]
            for i,r in enumerate(sub.itertuples()):
                labels.append((['Cool','Mid','Warm'][r.temp]+' / ' if row else '')+['Low','Mid','High'][r.rain])
                if r.status!='supported':
                    ax.text(.02,i,'Insufficient support',transform=ax.get_yaxis_transform(),va='center',color='gray')
                    continue
                ax.plot([r.spatial_lo,r.spatial_hi],[i,i],lw=2,color='#85a0b0')
                for key,marker,color,dy in [(metric,'o','#163950',0),('observer_equal','^','#bf5616',-.16),('grid_equal','s','#007b73',.16)]:
                    ax.scatter(getattr(r,key),i+dy,s=32,color=color,marker=marker,zorder=5)
            ax.set_yticks(range(len(labels)),labels)
            ax.set_ylim(len(labels)-.5,-.5)
            ax.axvline(0,color='#777',ls=':',lw=1)
            ax.grid(axis='y',alpha=.18)
            ax.spines[['top','right','left']].set_visible(False)
            if row==0:ax.set_title('C. '+d.species.iloc[0],fontstyle='italic',fontsize=14)
            ax.set_xlabel(['High-chroma gradient difference (pp)','Change in 3D ellipsoid volume (%)'][row])
            if j==0:ax.set_ylabel(['Precipitation','Temperature / precipitation'][row])
    for pair in axes:
        lo=min(a.get_xlim()[0] for a in pair); hi=max(a.get_xlim()[1] for a in pair)
        for a in pair:a.set_xlim(lo,hi)
    fig.suptitle('North America vs native range   |   Matched climate strata',fontsize=16)
    fig.legend([Line2D([],[],color=c,marker=m,ls='-' if not m else '') for c,m in [('#163950','o'),('#bf5616','^'),('#007b73','s'),('#85a0b0','')]],['Record weights','Equal observers','Equal 5° cells','Spatial reweighting (central 95%)'],loc='lower center',ncol=4,frameon=False)
    fig.tight_layout(rect=(0,.05,1,.99))
    fig.savefig(dest,metadata={'Date':None} if dest.endswith('.svg') else {})
if __name__=='__main__':
    draw(*sys.argv[1:])
