"""Privacy-screened display maps of the two actual Part I analysis cohorts.
Render pooled counts only (no source records, coordinates, taxon IDs or
per-taxon cell statistics). Hide pooled geographic cells with <5 records.
"""
import argparse,json,hashlib
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm,LinearSegmentedColormap
from matplotlib.collections import PatchCollection
from matplotlib.patches import Polygon,Rectangle
from analysis.v4.s1_climate_trait_hypervolume import load_source,geo_aggregate
from analysis.v5.part1_bidirectional_distance import EXTRA
BASE=Path("legacy/v3/reproducibility/figures/source/natural_earth_110m_land_outline.json")
EXPECTED={1:(7117,63,153843),5:(814,31,132998)}
def main():
    p=argparse.ArgumentParser()
    for n in ("source","receipt","out"):p.add_argument("--"+n,type=Path,required=True)
    a=p.parse_args();a.out.mkdir(parents=True,exist_ok=True)
    d,prov=load_source(a.source,a.receipt,EXTRA)
    assert len(d)==157822
    land=json.loads(BASE.read_text())["parts"]
    grids={};summary=[]
    for grain in (1,5):
        c,_=geo_aggregate(d,grain,EXTRA)
        assert (len(c),c.accepted_key.nunique(),int(c.n_photos.sum()))==EXPECTED[grain]
        pooled=c.groupby(["_latcell","_loncell"]).n_photos.sum().reset_index()
        keep=pooled.n_photos>=5
        assert int(pooled.n_photos.sum())==EXPECTED[grain][2]
        grids[grain]=pooled.loc[keep]
        summary.append(dict(degrees=grain,taxon_cells=len(c),taxa=c.accepted_key.nunique(),observations=int(c.n_photos.sum()),geographic_cells=len(pooled),shown_cells=int(keep.sum()),shown_records=int(pooled.loc[keep,"n_photos"].sum()),suppressed_cells=int((~keep).sum()),suppressed_records=int(pooled.loc[~keep,"n_photos"].sum())))
    maximum=max(g.n_photos.max() for g in grids.values())
    norm=LogNorm(vmin=5,vmax=maximum)
    cm=LinearSegmentedColormap.from_list("observations",["#cfdfa2","#70a393","#1b776e","#183e48"])
    for grain,g in grids.items():
        fig,ax=plt.subplots(figsize=(6.6,3.12),dpi=300)
        fig.patch.set_facecolor("#f5e9cb");ax.set_facecolor("#f5e9cb")
        pc=PatchCollection([Polygon(x,closed=True) for x in land],facecolor="#ded9c7",edgecolor="#f5e9cb",linewidth=.23)
        ax.add_collection(pc)
        rects=[Rectangle((-180+grain*int(j),-90+grain*int(i)),grain,grain) for i,j in g[["_latcell","_loncell"]].itertuples(index=False,name=None)]
        coll=PatchCollection(rects,cmap=cm,norm=norm,edgecolor="none")
        coll.set_array(g.n_photos.to_numpy(float));ax.add_collection(coll)
        ax.set(xlim=(-180,180),ylim=(-65,84),aspect="equal");ax.set_axis_off()
        fig.subplots_adjust(left=.015,right=.985,top=.985,bottom=.015)
        fig.savefig(a.out/f"native_{grain}deg.png",dpi=300,bbox_inches="tight",pad_inches=.02,facecolor=fig.get_facecolor())
        plt.close(fig)
    fig,ax=plt.subplots(figsize=(5.8,.30),dpi=300);fig.patch.set_facecolor("#f5e9cb")
    fig.subplots_adjust(left=.04,right=.96,top=.92,bottom=.25)
    ticks=[5,50,500,5000]
    cb=fig.colorbar(plt.cm.ScalarMappable(norm=norm,cmap=cm),cax=ax,orientation="horizontal",ticks=[x for x in ticks if x<=maximum])
    cb.ax.tick_params(labelsize=8,length=2,pad=1,colors="#214b35");cb.outline.set_visible(False)
    cb.ax.set_xticklabels([f"{x:,}" for x in ticks if x<=maximum])
    fig.savefig(a.out/"shared_legend.png",dpi=300,bbox_inches="tight",pad_inches=.03,facecolor=fig.get_facecolor());plt.close(fig)
    receipt=dict(cohorts=summary,source=prov,minimum_records=5,common_log_scale=[5,int(maximum)],basemap_sha256=hashlib.sha256(BASE.read_bytes()).hexdigest(),map_only=True)
    (a.out/"map_receipt.json").write_text(json.dumps(receipt,indent=2)+"\n")
    print("MAP_RECEIPT="+json.dumps(receipt),flush=True)
if __name__=="__main__":main()
