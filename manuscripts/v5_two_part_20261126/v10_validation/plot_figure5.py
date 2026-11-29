"""Render the revised Figure 5 using aggregate curve grids only."""
from pathlib import Path
import argparse
import pandas as pd
import numpy as np
import matplotlib
matplotlib.use('Agg')
from matplotlib import pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import FixedLocator, FixedFormatter, NullLocator

def render(jackknife,novel,out):
    jk=pd.read_csv(jackknife).query("species=='Cirsium vulgare'").sort_values('value')
    b=pd.read_csv(novel).query("species=='Cirsium vulgare' and trait=='chroma'")
    core=b.query("definition=='native_core95'").sort_values('value')
    extra=b.query("definition=='density_surplus'").sort_values('value')
    assert len(jk)==len(core)==len(extra)==101
    plt.rcParams.update({'font.family':'DejaVu Sans','font.size':8.1,'axes.labelsize':8.2,'pdf.fonttype':42,'svg.fonttype':'none','axes.spines.right':False,'axes.spines.top':False})
    fig,axs=plt.subplots(1,2,figsize=(7.2,3.55),sharex=True,sharey=True)
    fig.subplots_adjust(left=.10,right=.98,top=.78,bottom=.245,wspace=.16)
    styles=[('a', 'Introduced / native', '338 climate-matched pairs','#1d6565',jk,'ratio','jackknife_lower','jackknife_upper'),('b','Novel / analogous','146 pairs within introduced regions','#754780',core,'relative_enrichment','lo','hi')]
    for ax,(letter,title,sub,color,df,y,lo,hi) in zip(axs,styles):
        ax.set_yscale('log');ax.set_xlim(8,57.1);ax.set_ylim(.205,3.17)
        ticks=[.25,.5,1,2,3];ax.yaxis.set_major_locator(FixedLocator(ticks));ax.yaxis.set_major_formatter(FixedFormatter(['0.25','0.5','1','2','3']))
        ax.yaxis.set_minor_locator(NullLocator());ax.set_xticks([10,20,30,40,50]);ax.tick_params(length=3,color='#475859',pad=4)
        for s in ('bottom','left'):ax.spines[s].set_color('#556666');ax.spines[s].set_linewidth(.65)
        ax.axhline(1,color='#687574',lw=.85,ls=(0,(3,3)),zorder=1)
        ax.fill_between(df.value.to_numpy(),df[lo].to_numpy(),df[hi].to_numpy(),color=color,alpha=.17,lw=0)
        ax.plot(df.value,df[y],color=color,lw=2.1,zorder=3)
        ax.plot(29.2745628357,1,marker='o',color=color,markersize=3.1,zorder=4)
        ax.text(0,1.20,letter,transform=ax.transAxes,fontweight='bold',fontsize=11)
        ax.text(.09,1.20,title,transform=ax.transAxes,fontweight='bold',fontsize=10.5)
        ax.text(.09,1.075,sub,transform=ax.transAxes,fontsize=8.2,color='#3b4c4c')
    axs[1].plot(extra.value,extra.relative_enrichment,color='#4d494e',ls=(0,(4,3)),lw=1.2,zorder=3)
    axs[0].set_ylabel('Conditional relative density ratio')
    fig.text(.54,.128,'Photographed capitulum chroma (CIELAB C*)',ha='center',fontsize=9)
    fig.legend(handles=[Line2D([],[],color='#4d494e',ls=(0,(4,3)),lw=1.2,label='Panel b: alternative density-surplus definition (316 pairs)')],loc='lower center',bbox_to_anchor=(.54,.016),frameon=False,fontsize=7.7)
    fig.savefig(out.with_suffix('.pdf'),metadata={'Title':'Conditional chroma enrichment in Cirsium vulgare'})
    fig.savefig(out.with_suffix('.png'),dpi=450)
    fig.savefig(out.with_suffix('.svg'))
    plt.close(fig)
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('jackknife');p.add_argument('novel');p.add_argument('out',type=Path)
    a=p.parse_args();render(a.jackknife,a.novel,a.out)
