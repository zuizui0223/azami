"""Forest plots for the global and transatlantic gradients of C. vulgare."""
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib as mpl
mpl.use("Agg")
from matplotlib import pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import MultipleLocator

root=Path(__file__).resolve().parent
mpl.rcParams.update({'font.family':'DejaVu Sans','svg.fonttype':'none','pdf.fonttype':42,
                      'axes.spines.top':False,'axes.spines.right':False,
                      'axes.spines.left':False,'axes.spines.bottom':False})
ink='#142F44'
green='#037565'
rust='#AA4A2D'
text='#405C70'
pale='#DFE8EA'
groups=[('between','Between regions'),('between_month_adjusted','After adjusting season'),
        ('within','Within regions'),('within_month','Same region and month'),
        ('within_month_year','Same region, month and year'),('grid_month','Same 5° cell and month'),
        ('balanced_july','July'),('balanced_august','August')]
coords=[8,7,5.6,4.6,3.6,2.6,1.2,.2]
panels=['global','EU_NA']
names=['Global','Europe and Northern America']
def layer(panel):
    df=pd.read_csv(root/panel/'slopes.csv')
    return df[(df.weight=='overlap')&(df.axis=='BIO4')&(df.species=='Cirsium vulgare')&
              (df.arm!='difference')&df.metric.isin(dict(groups))].set_index(['metric','arm'])

def main():
    data=[layer(p) for p in panels]
    allrows=pd.concat(data)
    low=np.floor(allrows.lo.min()-.2)
    high=np.ceil(allrows.hi.max()+.2)
    fig,axs=plt.subplots(1,2,figsize=(11,6))
    fig.subplots_adjust(left=.259,right=.97,bottom=.19,top=.787,wspace=.15)
    fig.text(.04,.943,'Corolla chroma and temperature seasonality',weight='bold',color=ink,size=16)
    fig.text(.04,.897,'Cirsium vulgare',style='italic',color=text,size=10.8)
    fig.text(.174,.897,'·   Climate overlap weights',color=text,size=10.8)
    for i,(df,ax,name) in enumerate(zip(data,axs,names)):
        ax.set_xlim(low,high)
        ax.set_ylim(-.43,8.58)
        ax.xaxis.set_major_locator(MultipleLocator(2 if high-low<16 else 4))
        ax.set_yticks(coords,[v for k,v in groups] if not i else [])
        ax.tick_params(length=0,pad=6,labelsize=9.8,labelcolor=text)
        ax.set_title(name,color=ink,fontsize=11.2,weight='bold',loc='left',pad=11)
        ax.set_axisbelow(True)
        ax.grid(axis='x',color=pale,lw=.75)
        ax.axvline(0,color=text,lw=1)
        for yy in [6.3,1.9]:
            ax.axhline(yy,color=pale,lw=.9)
        for (metric,label),yy in zip(groups,coords):
            for offset,arm,col,marker in [(.14,'native',green,'o'),(-.14,'introduced',rust,'s')]:
                p=df.loc[metric,arm]
                ax.plot([p.lo,p.hi],[yy+offset]*2,color=col,lw=1.65)
                ax.scatter(p.estimate,yy+offset,marker=marker,s=32,zorder=4,c=col,edgecolor='white',linewidth=.55)
    fig.legend(handles=[Line2D([],[],marker=m,color=c,ms=6,lw=1.55,label=n) for m,c,n in
                       [('o',green,'Native'),('s',rust,'Introduced')]],loc='center right',
                       bbox_to_anchor=(.97,.92),ncol=2,labelcolor=ink,frameon=False)
    fig.text(.61,.098,'Partial slope in C* per pooled SD of temperature seasonality (BIO4)',ha='center',size=10.3,color=ink)
    fig.text(.04,.03,'Lines show central 95% spatial reweighting intervals. July and August use matched region weights and hemisphere-aligned months.',color=text,fontsize=9.1)
    fig.savefig(root/'seasonality.svg')
    fig.savefig(root/'seasonality.png',dpi=170)
    plt.close(fig)

if __name__=='__main__':
    main()
