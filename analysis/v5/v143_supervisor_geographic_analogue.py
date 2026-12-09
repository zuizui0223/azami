"""Targeted supervisor diagnostic: fixed climate analogues at comparable distances.
Original cohorts, scales, eight-cell draws, and climate masks. Aggregate only.
The matched estimand is descriptive/exploratory, not a spatial causal or genetic test.
"""
from pathlib import Path
import json
from collections import defaultdict
import numpy as np
import pandas as pd
from scipy.spatial.distance import cdist
from analysis.v5.v143_supervisor_monthly_rain import recover_native, EXPECTED, EXTRA
from analysis.v4.s1_climate_trait_hypervolume import geo_aggregate, standardise_cells
from analysis.v4 import s1_h3_climate_analogue_alignment as h

OUT=Path("work/submission/supervisor_geography")
CALIPER=np.log(1.25)
THRESH=h.CLIMATE_ANALOG_Z*np.sqrt(5/3)
FAR=1000.
B=3999

def xyz(a):
    a=np.deg2rad(np.asarray(a))
    lat,lon=a[:,0],a[:,1]
    return np.column_stack([np.cos(lat)*np.cos(lon),np.cos(lat)*np.sin(lon),np.sin(lat)])

def distances(a,b):
    return 2*6371.0088*np.arcsin(np.clip(cdist(xyz(a),xyz(b))/2,0,1))

def anchor_rows(near,trait,geo,min_km):
    """For each anchor, match climate analog endpoints to nearest nonanalog
    endpoint in log geographic distance. Reuse allowed; average at anchor,
    not an independent pair count. Trait values never enter matching."""
    ans=[]
    for row in range(geo.shape[0]):
        eligible=(geo[row]>=max(1.,min_km))
        a=np.flatnonzero(near[row]&eligible)
        b=np.flatnonzero(~near[row]&eligible)
        if not len(a) or not len(b): continue
        da,db=geo[row,a],geo[row,b]
        gap=np.abs(np.log(da[:,None]/db[None,:]))
        j=np.argmin(gap,axis=1)
        ok=gap[np.arange(len(a)),j]<=CALIPER+1e-12
        if not ok.any():continue
        u,v=a[ok],b[j[ok]]
        ans.append([np.mean(trait[row,v]-trait[row,u]),np.mean(geo[row,u]),
                    np.mean(geo[row,v]),np.mean(np.log(geo[row,v]/geo[row,u])),
                    np.mean(np.abs(np.log(geo[row,v]/geo[row,u]))),len(u)])
    return ans

def calculate(frame,grain):
    cells,_=geo_aggregate(frame,grain,EXTRA)
    z,_=standardise_cells(cells,EXTRA)
    taxa=h.eligible_taxa(z)
    assert (len(taxa),len(cells),int(cells.n_photos.sum()))==EXPECTED[grain]
    for t,(key,g) in zip(taxa,z.groupby("accepted_key",sort=True),strict=True):
        assert t["taxon"]==str(key)
        t["x"]=np.column_stack([t["x"],g[["_z6","_z7"]].to_numpy()])
        t["geo"]=g[["latitude","longitude"]].to_numpy()
    k=len(taxa)
    rng=np.random.default_rng(20261109)
    results={key:defaultdict(list) for key in [(s,d) for s in ("within_taxon","cross_taxon") for d in (0.,FAR)]}
    orig=[]
    qualified=0
    for rep in range(24):
        ids=[rng.choice(len(t["x"]),8,replace=False) for t in taxa]
        x=np.stack([t["x"][a] for t,a in zip(taxa,ids)])
        y=np.stack([t["y"][a] for t,a in zip(taxa,ids)])
        geo=np.stack([t["geo"][a] for t,a in zip(taxa,ids)])
        p,s=h.matched_pairs(x,y,np.array([t["sector"] for t in taxa]),THRESH)
        if s["status"]!="qualified":continue
        qualified+=1
        u,v=np.triu_indices(8,1)
        near=np.linalg.norm(x[:,u]-x[:,v],axis=2)<=THRESH
        dd=np.linalg.norm(y[:,u]-y[:,v],axis=2)
        ok=(near.sum(1)>=2)&(near.sum(1)<len(u))
        orig.append(np.mean(dd[ok].mean(1)-(dd[ok]*near[ok]).sum(1)/near[ok].sum(1)))
        for i in np.flatnonzero(ok):
            a=cdist(x[i],x[i])<=THRESH
            b=cdist(y[i],y[i])
            g=distances(geo[i],geo[i])
            for d in (0.,FAR):
                q=anchor_rows(a,b,g,d)
                if q:results[("within_taxon",d)][(i,i)].extend(q)
        for i,j,a,b in zip(p["i"],p["j"],p["mask"],p["d"]):
            g=distances(geo[i],geo[j])
            for d in (0.,FAR):
                q=anchor_rows(a,b,g,d)+anchor_rows(a.T,b.T,g.T,d)
                if q:results[("cross_taxon",d)][(int(i),int(j))].extend(q)
    assert qualified==24 and len(orig)==24
    ref=pd.read_csv("analysis/v5/results/native_seasonality/v5_within_analogue_seasonal.csv")
    np.testing.assert_allclose(np.mean(orig),ref.loc[ref.degrees==grain,"observed"].iloc[0],rtol=1e-8,atol=1e-10)
    rows=[]
    mult=np.random.default_rng(20261205).multinomial(k,np.full(k,1/k),size=B)
    for (scope,d),data in results.items():
        keys=list(data)
        if not keys:
            rows.append(dict(grain=grain,scope=scope,min_distance_km=d,status="no_support",groups=0,taxa=0))
            continue
        a=np.array([np.mean(data[z],axis=0) for z in keys])
        i,j=np.array(keys).T
        nt=len(set(i)|set(j))
        w=mult[:,i].astype(float)
        if scope=="cross_taxon":w*=mult[:,j]
        valid=w.sum(1)>0
        status="estimated" if len(a)>=10 and nt>=10 and valid.mean()>=.95 else "limited_support"
        boot=w[valid]@a[:,0]/w[valid].sum(1)
        # Eight predeclared diagnostic endpoints, including unsupported ones.
        q=np.quantile(boot,[.025,.975,.05/(2*8),1-.05/(2*8)]) if status=="estimated" else [np.nan]*4
        m=a.mean(0)
        rows.append(dict(grain=grain,scope=scope,min_distance_km=d,status=status,
            groups=len(keys),taxa=nt,anchor_draws=sum(len(v) for v in data.values()),
            matched_endpoint_draws=int(sum(sum(x[5] for x in v) for v in data.values())),
            advantage=m[0],analog_distance_km=m[1],nonanalog_distance_km=m[2],
            log_distance_imbalance=m[3],mean_abs_log_distance_gap=m[4],
            pointwise_lo=q[0],pointwise_hi=q[1],bonf8_lo=q[2],bonf8_hi=q[3],
            positive_bonf8=bool(q[2]>0),bootstrap_success=int(valid.sum()),
            original_within_observed=np.mean(orig),original_draws=qualified))
    return rows

def selftest():
    # Equal distance, only the climate-analogue endpoint is more similar.
    x=anchor_rows(np.array([[True,False]]),np.array([[1.,3.]]),np.array([[1000.,1100.]]),FAR)
    assert len(x)==1 and x[0][0]==2.
    assert not anchor_rows(np.array([[True,False]]),np.array([[1.,3.]]),np.array([[1000.,1500.]]),0.)
    np.testing.assert_allclose(distances([[0.,0.]],[[0.,90.]]),[[6371.0088*np.pi/2]])

def main():
    selftest()
    OUT.mkdir(parents=True,exist_ok=True)
    f=recover_native()
    rows=[]
    for g in (1,5):rows.extend(calculate(f,g))
    assert len(rows)==8
    pd.DataFrame(rows).to_csv(OUT/"distance_matched_analogue.csv",index=False)
    (OUT/"receipt.json").write_text(json.dumps(dict(status="GEOGRAPHIC_ANALOGUE_DIAGNOSTIC_COMPLETE",
        original_records=len(f),original_taxa=f.accepted_key.nunique(),draws=24,
        threshold=THRESH,log_distance_caliper=CALIPER,far_km=FAR,
        estimand="nonanalog minus analog 3D trait distance, same anchor and taxon or taxon pair, comparable great-circle distance",
        inference="taxon bootstrap; dyadic shared-taxon weights, Bonferroni eight percentile intervals; conditional post-result sensitivity, not a spatial permutation or causal test",
        limitation="Taxa need not be phylogenetically independent; anchor reuse, repeated draws and unmeasured geography/genetics remain. No independent observations assumed within taxon groups."),indent=2)+"\n")

if __name__=="__main__":main()
