"""Stage 2 descriptive distance to frozen five-axis climate analogues.
No ancestry assignments, new matching, significance tests, or raw exports.
"""
import sys
import json
from pathlib import Path
import numpy as np
import pandas as pd
from analysis.v5 import part2_matched_continuous as r
from analysis.v5 import v143_part2_unified_distribution as u
from analysis.v5 import v143_part2_invasion_distance as d
from analysis.v5.phenotype_redistribution import weighted_quantile

OUT=r.ROOT/"part2_paired_analogue_distance"
GEO_EDGES=np.array([0.,5000.,10000.,15000.,21000.])
CLIMATE_EDGES=np.array([0.,.15,.30,r.CALIPER+1e-9])

def grid_coords(c):
    return c.assign(latitude=c.i-89.5,longitude=c.j-179.5)

def summarize(sp,a,b,va,vb,ia,ib):
    ca=a[list(r.AXES)].to_numpy();cb=b[list(r.AXES)].to_numpy()
    sd=ca.std(0);mu=ca.mean(0)
    assert (sd>0).all()
    xa=(ca-mu)/sd;xb=(cb-mu)/sd
    l,h=r.match_one(xa,xb,tuple(range(5)))
    assert len(l)==len(h)==u.EXPECTED[sp][6]
    assert len(np.unique(l))==len(l)==len(np.unique(h))
    z=xb[h]-xa[l]
    cd=np.sqrt(np.mean(z*z,axis=1))
    assert cd.max()<=r.CALIPER+1e-10 and abs(z).max()<=r.MAX_AXIS+1e-10
    order=[r.NAMES.index(t) for t in d.TRAITS]
    va=va[:,order];vb=vb[:,order]
    # Replay exact original equal-cell chroma width, not the cell-median estimand.
    v0,i0,k0=u.select(va,ia,l);v1,i1,k1=u.select(vb,ib,h)
    q0=weighted_quantile(v0[:,0],u.cell_weights(i0,k0),[.1,.9])
    q1=weighted_quantile(v1[:,0],u.cell_weights(i1,k1),[.1,.9])
    ref=pd.read_csv("manuscripts/v5_two_part_20261126/part2_direct_marginal_20261201.csv")
    old=ref[(ref.species==sp)&(ref.contrast=="range_width")].iloc[0]
    np.testing.assert_allclose([q0[1]-q0[0],q1[1]-q1[0]],[old.reference,old.comparison],atol=1e-8)
    nt=np.stack([np.median(va[ia==i],axis=0) for i in range(len(a))])
    it=np.stack([np.median(vb[ib==i],axis=0) for i in range(len(b))])
    ts=nt.std(0);assert (ts>0).all()
    delta=(it[h]-nt[l])/ts
    rms=np.sqrt(np.mean(delta*delta,axis=1))
    aa=grid_coords(a.iloc[l].reset_index(drop=True));bb=grid_coords(b.iloc[h].reset_index(drop=True))
    gd=np.diag(d.great_circle(aa[["latitude","longitude"]],bb[["latitude","longitude"]]))
    rows=[];overlap=[]
    def report(kind,label,mask):
        row=dict(species=sp,group_type=kind,group=label,pairs=int(mask.sum()),
                 native_blocks=int(aa.loc[mask,"block"].nunique()),introduced_blocks=int(bb.loc[mask,"block"].nunique()),
                 status="descriptive" if mask.sum()>=5 else "sparse")
        if mask.sum()>=5:
            row.update(geo_median_km=np.median(gd[mask]),geo_q10_km=np.quantile(gd[mask],.1),
                       geo_q90_km=np.quantile(gd[mask],.9),climate_rms_median=np.median(cd[mask]),
                       climate_rms_max=cd[mask].max(),joint_rms_mean=rms[mask].mean(),
                       **{f"{t}_signed_mean_native_sd":delta[mask,j].mean() for j,t in enumerate(d.TRAITS)})
        rows.append(row)
    for (kind,label),mask in d.group_masks(bb).items():
        report(kind,label,mask)
    north=bb.latitude.to_numpy()>=0
    for g in range(len(GEO_EDGES)-1):
        for k in range(len(CLIMATE_EDGES)-1):
            mask=(gd>=GEO_EDGES[g])&(gd<GEO_EDGES[g+1])&(cd>=CLIMATE_EDGES[k])&(cd<CLIMATE_EDGES[k+1])
            n0=int((mask&north).sum());n1=int((mask&~north).sum())
            overlap.append(dict(species=sp,geo_lower_km=GEO_EDGES[g],geo_upper_km=GEO_EDGES[g+1],
                climate_lower=CLIMATE_EDGES[k],climate_upper=CLIMATE_EDGES[k+1],north_pairs=n0,south_pairs=n1,
                common_support_5_each=n0>=5 and n1>=5))
    assert sum(x["north_pairs"]+x["south_pairs"] for x in overlap)==len(l)
    receipt=dict(species=sp,pairs=len(l),width_native=q0[1]-q0[0],width_introduced=q1[1]-q1[0],
        max_climate_rms=cd.max(),max_axis_difference=abs(z).max(),status="replay_passed")
    return rows,overlap,receipt

def self_test():
    np.testing.assert_allclose(grid_coords(pd.DataFrame({"i":[0,90,179],"j":[0,180,359]}))[["latitude","longitude"]],
        [[-89.5,-179.5],[.5,.5],[89.5,179.5]])
    np.testing.assert_allclose(d.great_circle([[0,179]],[[0,-179]]),[[222.390160467]],rtol=1e-8)
    assert np.all(np.diff(GEO_EDGES)>0) and np.all(np.diff(CLIMATE_EDGES)>0)
    print("Grid, geodesic and fixed overlap-bin tests passed")

def main():
    OUT.mkdir(parents=True,exist_ok=True)
    auth=r.authority_source((r.ROOT/"private/authority350.zip").read_bytes())
    wild=pd.read_csv(r.ROOT/"private/focal_wild.csv.gz",dtype={"obs_id":str},low_memory=False)
    u.require(len(wild)==297622,"wild roster drift")
    wild["_cell"]=r.angular_cells(wild.latitude,wild.longitude)
    wild=wild.sort_values("obs_id").drop_duplicates(["taxon_name","range_state","_cell","user_id"]).copy()
    u.require(len(wild)==144178,"deduplication drift")
    land=r.background_mesh(auth)
    wild,land,_=r.apply_original_five_CHELSA(wild,land,source_meta=Path("analysis/v4/environment_source_metadata.json"),work=r.ROOT/"private/rasters")
    measured=r.load_three_axis(r.ROOT/"private/original-measured.csv.gz")
    wild=wild.drop(columns=[c for c in measured if c!="obs_id"],errors="ignore").merge(measured,on="obs_id",how="left",validate="one_to_one")
    rows=[];overlap=[];replay=[]
    for sp,f in wild.groupby("taxon_name",sort=True):
        f=f.dropna(subset=list(r.AXES)).copy()
        (a,va,ia),(b,vb,ib)=[r.cell_data(f.loc[f.range_state==label],1) for label in r.RANGES]
        s,o,v=summarize(sp,a,b,va,vb,ia,ib)
        rows.extend(s);overlap.extend(o);replay.append(v)
    assert len(rows)==22 and len(overlap)==24 and len(replay)==2
    for name,table in (("paired_analogue_regions",rows),("hemisphere_joint_support",overlap),("replay",replay)):
        pd.DataFrame(table).to_csv(OUT/(name+".csv"),index=False)
    (OUT/"receipt.json").write_text(json.dumps(dict(status="COMPLETE",replays=2,tests=0,
        geographic_distance="1-degree grid centers of observed climate-analogue pairs, not origin",
        overlap="fixed absolute bins, descriptive support only"),indent=2)+"\n")
    print("aggregate paired analogue outputs complete")

if __name__=="__main__":
    if "--self-test" in sys.argv:self_test()
    else:main()
