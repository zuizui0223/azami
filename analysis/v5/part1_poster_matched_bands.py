"""Visualize the existing geography-matched contrast over distance bands.
Same matched dyads, draw and group weights as the archived effect. No new P values.
Only aggregates with broad group support; no taxa, cells, or locations exported.
"""
import argparse,json
from pathlib import Path
import numpy as np
import pandas as pd
from analysis.v5.part1_bidirectional_distance import EXTRA,DRAWS,ANALOGUE_RMS,GEO_TOL,groups_for,group_distances
from analysis.v5.part1_poster_distance_curves import cohort,draws
from analysis.v4.s1_climate_trait_hypervolume import load_source,geo_aggregate,standardise_cells

EDGES=np.array([0,250,500,1000,2000,4000,8000,20040.])
ENDPOINTS=("joint","angle","chroma","outline")

def summarize(taxa,deg,within):
    sec=np.array([t["sector"] for t in taxa])
    i,j=groups_for(sec,within)
    ng=len(i); nb=len(EDGES)-1
    # Each match has an identical weight for its two sides. The anchor for the
    # distance band is the midpoint of the two log-transformed geo distances.
    sums=np.zeros((ng,nb,2,4)); mass=np.zeros((ng,nb))
    geo=np.zeros((ng,nb,2));clim=np.zeros((ng,nb,2))
    nd=np.zeros(ng,int)
    for x,y,g in draws(taxa):
        for k,(a,b) in enumerate(zip(i,j)):
            d,f=group_distances(x,y,g,a,b,within)
            near=np.flatnonzero(d[:,0]<=ANALOGUE_RMS)
            far=np.flatnonzero(d[:,0]>ANALOGUE_RMS)
            if not len(near) or not len(far):continue
            gap=np.abs(d[near,1,None]-d[far,1])
            best=gap.min(1); valid=best<=GEO_TOL
            if not valid.any():continue
            left=near[valid]; ties=np.isclose(gap[valid],best[valid,None],rtol=0,atol=1e-12)
            w=ties/ties.sum(1,keepdims=True)
            ref=w@f[far]; ref_g=w@d[far,1];ref_c=w@d[far,0]
            middle=100*np.expm1((d[left,1]+ref_g)/2)
            bins=np.clip(np.searchsorted(EDGES,middle,side="right")-1,0,nb-1)
            for m in range(len(left)):
                z=bins[m];wt=1/len(left)
                mass[k,z]+=wt
                sums[k,z,0]+=wt*f[left[m]];sums[k,z,1]+=wt*ref[m]
                geo[k,z]+=wt*100*np.expm1([d[left[m],1],ref_g[m]])
                clim[k,z]+=wt*np.array([d[left[m],0],ref_c[m]])
            nd[k]+=1
    ok=nd>=(DRAWS+1)//2
    sums=sums[ok]/nd[ok,None,None,None];mass=mass[ok]/nd[ok,None]
    geo=geo[ok]/nd[ok,None,None];clim=clim[ok]/nd[ok,None,None]
    total=mass.sum()
    np.testing.assert_allclose(total,ok.sum(),atol=1e-9)
    allmean=sums.sum((0,1))/total
    delta=allmean[0,0]-allmean[1,0]
    expected={(1,True):(-.0383262329,58),(1,False):(-.0159389954,240),
              (5,True):(-.261276664,30),(5,False):(-.102034852,123)}[deg,within]
    assert abs(delta-expected[0])<2e-6 and ok.sum()==expected[1]
    rows=[]
    level="within" if within else "between"
    for k in range(nb):
        m=mass[:,k].sum()
        n=int((mass[:,k]>0).sum())
        # No data-dependent merging, and no per-bin statistical claims.
        support=n>=(8 if within else 20) and m>=3
        if support:
            v=sums[:,k].sum(0)/m
            gg=geo[:,k].sum(0)/m
            cc=clim[:,k].sum(0)/m
            rows.append(dict(degrees=deg,level=level,low=EDGES[k],high=EDGES[k+1],
                groups=n,weight=m,geo_analogue=gg[0],geo_control=gg[1],
                climate_analogue=cc[0],climate_control=cc[1],
                analogue=v[0,0],control=v[1,0]))
        else:
            rows.append(dict(degrees=deg,level=level,low=EDGES[k],high=EDGES[k+1],
                groups=n,weight=m))
    return rows,dict(degrees=deg,level=level,groups=int(ok.sum()),delta=float(delta),
        analogue=allmean[0].tolist(),control=allmean[1].tolist())

def main():
    p=argparse.ArgumentParser()
    for n in ("source","receipt","out"):p.add_argument("--"+n,type=Path,required=True)
    a=p.parse_args();d,_=load_source(a.source,a.receipt,EXTRA);assert len(d)==157822
    rows=[];summary=[]
    for deg,expected in [(1,(63,7117)),(5,(31,814))]:
        c,_=geo_aggregate(d,deg,EXTRA);z,_=standardise_cells(c,EXTRA)
        taxa=cohort(z);assert (len(taxa),len(z))==expected
        for within in (True,False):
            r,s=summarize(taxa,deg,within);rows.extend(r);summary.append(s)
    t=pd.DataFrame(rows);a.out.mkdir(parents=True,exist_ok=True)
    t.to_csv(a.out/"matched_distance_bands.csv",index=False)
    (a.out/"matched_trait_profiles.json").write_text(json.dumps(summary,indent=2)+"\n")
    print("BANDS_BEGIN\n"+t.to_csv(index=False,float_format="%.9g")+"BANDS_END",flush=True)
    print("PROFILES="+json.dumps(summary),flush=True)
    print("PASS exact archived matched contrasts and equal-group weights")
if __name__=="__main__":main()
