"""Poster-only paired comparison rendering, based on frozen V5 match definitions.
Output anonymized aggregate taxon-level line plot, no taxon names or raw records.
Uses the existing inference (not new tests).
"""
from pathlib import Path
import argparse,json
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from analysis.v5.part1_bidirectional_distance import EXTRA,DRAWS,ANALOGUE_RMS,GEO_TOL,group_distances,analogue_contrast
from analysis.v5.part1_poster_distance_curves import cohort,draws
from analysis.v4.s1_climate_trait_hypervolume import load_source,geo_aggregate,standardise_cells

def main():
    p=argparse.ArgumentParser()
    for name in ("source","receipt","out"):p.add_argument("--"+name,type=Path,required=True)
    a=p.parse_args()
    d,_=load_source(a.source,a.receipt,EXTRA);assert len(d)==157822
    c,_=geo_aggregate(d,5,EXTRA);z,_=standardise_cells(c,EXTRA)
    taxa=cohort(z);assert (len(taxa),len(z))==(31,814)
    sums=np.zeros((len(taxa),2));n=np.zeros(len(taxa),int)
    for x,y,g in draws(taxa):
        for k in range(len(taxa)):
            dd,f=group_distances(x,y,g,k,k,True)
            near=np.flatnonzero(dd[:,0]<=ANALOGUE_RMS)
            far=np.flatnonzero(dd[:,0]>ANALOGUE_RMS)
            if not len(near) or not len(far):continue
            gap=np.abs(dd[near,1,None]-dd[far,1]);best=gap.min(1);ok=best<=GEO_TOL
            if not ok.any():continue
            ties=np.isclose(gap[ok],best[ok,None],rtol=0,atol=1e-12)
            ref=(ties@f[far,0])/ties.sum(1)
            v=np.array([ref.mean(),f[near[ok],0].mean()])
            np.testing.assert_allclose(v[1]-v[0],analogue_contrast(dd,f)[0][0],atol=1e-12)
            sums[k]+=v;n[k]+=1
    keep=n>=(DRAWS+1)//2
    v=sums[keep]/n[keep,None];delta=v[:,1]-v[:,0]
    np.testing.assert_allclose(v.mean(0),[1.6177311064333335,1.3564544425130785],atol=2e-8)
    assert (len(v),int((delta<0).sum()),int((delta>0).sum()))==(30,22,8)
    # Plot no identifiers; stable draw order is independent of taxon order.
    order=np.argsort(delta)
    fig,ax=plt.subplots(figsize=(4.5,2.25),dpi=300,facecolor="#f3e8cc")
    fig.subplots_adjust(left=.13,right=.96,bottom=.08,top=.98)
    ax.set_facecolor("#f3e8cc")
    for k in order:
        col="#22654c" if delta[k]<0 else "#b86d39"
        ax.plot([0,1],v[k],color=col,lw=1.0,alpha=.43,marker="o",ms=2.6)
    ax.plot([0,1],v.mean(0),color="#153e32",lw=3.0,marker="D",ms=6,markeredgecolor="#f3e8cc",zorder=5)
    ax.set_xlim(-.15,1.15);ax.set_ylim(0,max(3,np.ceil(v.max()*2)/2))
    ax.set_xticks([0,1]);ax.set_xticklabels([])
    ax.tick_params(axis="both",labelsize=11,color="#34584b",labelcolor="#21483d",length=3)
    for sp in ["top","right"]:ax.spines[sp].set_visible(False)
    for sp in ["bottom","left"]:ax.spines[sp].set_color("#34584b")
    ax.grid(axis="y",color="#a79c80",alpha=.25,lw=.7);ax.set_axisbelow(True)
    a.out.mkdir(parents=True,exist_ok=True)
    fig.savefig(a.out/"paired_taxon_comparison.png",dpi=400,facecolor=fig.get_facecolor())
    plt.close(fig)
    print("PASS source-matched anonymous paired visualization: 30 taxa, 22 lower, 8 higher; original means and delta verified")
if __name__=="__main__":main()
