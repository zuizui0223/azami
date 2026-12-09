"""Observed wet-versus-dry orientation-state contrast on fixed continuous coordinates.
No regression, probability prediction, orientation threshold search, or grid aggregation.
"""
import argparse
import json
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
from analysis.v5 import v143_orientation_probability as P
from analysis.v5.part1_bidirectional_distance import ANALOGUE_RMS

GEO_KM=100.
MIN_PAIRS=8
MIN_TAXA=8
MIN_BLOCKS=8
MIN_CLUSTERS=8
BALANCE=.10
NBOOT=1999
SEED=20261209
TERMS=("dry_fraction","wet_fraction","wet_minus_dry")

def sites(geo,x,y):
    geo=np.asarray(geo,float).copy()
    geo[:,1]=(geo[:,1]+180)%360-180
    geo[np.abs(geo[:,0])==90,1]=0
    loc,ix,n=np.unique(geo,axis=0,return_inverse=True,return_counts=True)
    mu=np.column_stack([np.bincount(ix,weights=x[:,j])/n for j in range(5)])
    assert np.max(np.abs(x-mu[ix]))<1e-8, "Same-coordinate climate mismatch"
    prob=np.bincount(ix,weights=y)/n
    return loc,mu,prob,n

def match(geo,x):
    rain=x[:,0];med=np.median(rain)
    low=np.flatnonzero(rain<med);high=np.flatnonzero(rain>med)
    if len(low)==0 or len(high)==0:
        return low,high,np.empty(0,int),np.empty(0,int)
    # Combined ellipsoidal distance: d^2=(geo chord/100km chord)^2+
    # (other-four climate RMS / historical analogue RMS)^2.
    # Reciprocal nearest matches are one-to-one without outcome use.
    radius=2*np.sin(GEO_KM/(2*P.F.EARTH))
    f=np.column_stack([P.F.unit(geo)/radius,x[:,1:]/(2*ANALOGUE_RMS)])
    dh,jh=cKDTree(f[high]).query(f[low],k=1,workers=1)
    dl,jl=cKDTree(f[low]).query(f[high],k=1,workers=1)
    i=np.arange(len(low));ok=(dh<=1)&(jl[jh]==i)&(dl[jh]<=1)
    a=low[ok];b=high[jh[ok]]
    assert len(np.unique(a))==len(a) and len(np.unique(b))==len(b)
    assert np.all(rain[b]>rain[a])
    return low,high,a,b

def summarize(pairs,weight,gate):
    # Each site appears at most once. Shared block and taxonomic-cluster
    # positive multipliers on pair weights, conditional on matched design.
    y=np.column_stack([pairs.dry,pairs.wet,pairs.wet-pairs.dry])
    count=pairs.groupby("taxon").taxon.transform("size").to_numpy()
    w=np.ones(len(pairs)) if weight=="equal_pair" else 1/count
    cl=np.unique(pairs.cluster,return_inverse=True)[1]
    a,b=pairs.block_a.to_numpy(int),pairs.block_b.to_numpy(int)
    nb=162;nc=int(cl.max()+1)
    keys,ix=np.unique(np.column_stack([cl,np.minimum(a,b),np.maximum(a,b)]),axis=0,return_inverse=True)
    den=np.bincount(ix,weights=w)
    num=np.column_stack([np.bincount(ix,weights=w*y[:,j]) for j in range(3)])
    point=num.sum(0)/den.sum()
    assert abs(point[2]-point[1]+point[0])<1e-12
    boot=np.empty((NBOOT,3));rng=np.random.default_rng(SEED)
    wb=rng.exponential(size=(NBOOT,nb));wc=rng.exponential(size=(NBOOT,nc))
    for lo in range(0,NBOOT,64):
        hi=min(NBOOT,lo+64)
        z=wc[lo:hi,keys[:,0]]*np.sqrt(wb[lo:hi,keys[:,1]]*wb[lo:hi,keys[:,2]])
        boot[lo:hi]=(z@num)/(z@den)[:,None]
    assert np.max(np.abs(boot[:,2]-boot[:,1]+boot[:,0]))<1e-12
    q=np.quantile(boot,[.025,.975],axis=0) if gate else np.full((2,3),np.nan)
    return [dict(weight=weight,term=t,estimate=float(point[j]),lo=float(q[0,j]),
                 hi=float(q[1,j]),valid=NBOOT if gate else 0)
            for j,t in enumerate(TERMS)]

def selftest():
    # Exact coordinate means and outcome-blind, disjoint nearest pairs.
    geo=np.column_stack([np.repeat(np.arange(8)*1.5,2)+np.tile([0,.02],8),np.zeros(16)])
    x=np.zeros((16,5));x[:,0]=np.tile([-1.,1.],8)
    y=np.tile([0.,1.],8)
    loc,m,p,n=sites(np.vstack([geo,geo[0]]),np.vstack([x,x[0]]),np.r_[y,1.])
    assert len(loc)==16 and p[0]==.5 and n[0]==2
    low,high,a,b=match(loc,m)
    assert len(a)==8 and len(b)==8 and np.all(m[b,0]-m[a,0]==2)
    assert np.all(np.linalg.norm(P.F.unit(loc[a])-P.F.unit(loc[b]),axis=1)*P.F.EARTH<3)
    t=pd.DataFrame(dict(taxon=np.repeat([0,1],4),cluster=np.repeat([0,1],4),
        block_a=np.arange(8),block_b=np.arange(8),dry=np.zeros(8),wet=np.ones(8)))
    z=summarize(t,"equal_taxon",True)
    # Separate BLAS reductions of the identical numerator and denominator
    # can differ at machine precision. Keep the same arithmetic, test tolerance.
    np.testing.assert_allclose([z[-1]["estimate"],z[-1]["lo"],z[-1]["hi"]],
                               [1.,1.,1.],rtol=0,atol=1e-12)
    print("PASS exact site aggregation, reciprocal matches and paired probability arithmetic",flush=True)

def main():
    p=argparse.ArgumentParser()
    for k in ("source","receipt","out"):p.add_argument("--"+k,type=Path)
    p.add_argument("--self-test",action="store_true");a=p.parse_args()
    if a.self_test:selftest();return
    B=P.B;J=P.J;F=P.F
    d,_=B.load_source(a.source,a.receipt,B.EXTRA)
    assert (len(d),d.accepted_key.nunique())==(157822,242)
    raw=pd.read_csv(a.source,usecols=["accepted_key","taxon_name"],low_memory=False)
    table=pd.read_csv(P.MAP);assert len(table)==174 and table.species.is_unique
    mp=dict(zip(table.species,table.scheme+":"+table.section))
    g,keys=pd.factorize(d.accepted_key,sort=True)
    sections=P.resolve(raw,list(keys),mp);cl=J.section_clusters(g,sections)
    geo=d[["latitude","longitude"]].to_numpy(float)
    _,center,sd=B.prepare(d,"photo_equal")
    x=(d[list(B.CLIMATE+B.EXTRA)].to_numpy(float)-center[:5])/sd[:5]
    angle=d[B.PHENOTYPE[0]].to_numpy(float);y=(angle>90).astype(float)
    assert (int(y.sum()),int((angle==90).sum()))==(48975,0)
    frames=[];before=[];site_count=ties=0;any_pairs=all_pairs=0;candidate_wet=candidate_dry=0
    retained_records=0;qualifying_candidates=0
    for k in range(len(keys)):
        ix=np.flatnonzero(g==k)
        loc,m,p,n=sites(geo[ix],x[ix],y[ix]);site_count+=len(loc)
        low,high,i,j=match(loc,m)
        ties+=len(loc)-len(low)-len(high);candidate_wet+=len(high);candidate_dry+=len(low)
        all_pairs+=len(i);any_pairs+=bool(len(i))
        if len(i)<MIN_PAIRS:continue
        qualifying_candidates+=len(low)+len(high)
        retained_records+=int(n[i].sum()+n[j].sum())
        ba,bb=F.block(loc[i]),F.block(loc[j])
        chord=np.linalg.norm(F.unit(loc[i])-F.unit(loc[j]),axis=1)
        km=2*F.EARTH*np.arcsin(np.clip(chord/2,0,1))
        rms=np.sqrt(np.mean((m[j,1:]-m[i,1:])**2,axis=1))
        assert (km<=GEO_KM+1e-8).all() and (rms<=ANALOGUE_RMS+1e-8).all()
        a0=dict(taxon=k,cluster=int(cl[ix[0]]),block_a=ba,block_b=bb,dry=p[i],wet=p[j],
                distance_km=km,climate_rms=rms,rain_difference_mm=(m[j,0]-m[i,0])*sd[0])
        a0.update({f"diff_{h}":m[j,h]-m[i,h] for h in range(1,5)})
        frames.append(pd.DataFrame(a0))
        before.append(dict(dry=float(p[low].mean()),wet=float(p[high].mean()),
                     **{f"diff_{h}":float(m[high,h].mean()-m[low,h].mean()) for h in range(1,5)}))
    pairs=pd.concat(frames,ignore_index=True) if frames else pd.DataFrame()
    support=dict(source_records=len(d),candidate_taxa=len(keys),exact_taxon_locations=site_count,
        median_ties=ties,candidate_wet_locations=candidate_wet,candidate_dry_locations=candidate_dry,
        taxa_any_reciprocal_pair=any_pairs,all_reciprocal_pairs=all_pairs,
        matched_taxa=len(frames),matched_pairs=len(pairs),matched_observations=retained_records,
        matched_fraction_of_qualifying_taxon_candidates=(2*len(pairs)/qualifying_candidates if qualifying_candidates else 0),
        geo_caliper_km=GEO_KM,climate_rms_caliper=float(ANALOGUE_RMS),min_pairs_per_taxon=MIN_PAIRS)
    rows=[];balance=[]
    if len(pairs):
        q=pairs.groupby("taxon").mean(numeric_only=True)
        b=pd.DataFrame(before)
        for h,axis in enumerate(B.AXES[1:],1):
            balance.append(dict(axis=axis,before_global_sd=float(b[f"diff_{h}"].mean()),
                         after_global_sd=float(q[f"diff_{h}"].mean()),
                         after_mean_abs_pair_difference_global_sd=float(np.mean(
                            pairs.assign(ab=pairs[f"diff_{h}"].abs()).groupby("taxon").ab.mean()))))
        maximb=max(abs(v["after_global_sd"]) for v in balance)
        blocks=len(np.unique(np.r_[pairs.block_a,pairs.block_b]))
        clusters=pairs.cluster.nunique()
        gate=bool(len(frames)>=MIN_TAXA and blocks>=MIN_BLOCKS and clusters>=MIN_CLUSTERS and maximb<=BALANCE)
        support.update(geographic_blocks=blocks,taxonomic_clusters=int(clusters),max_absolute_balance=maximb,
            mean_unmatched_dry=float(b.dry.mean()),mean_unmatched_wet=float(b.wet.mean()),
            taxa_positive=int((q.wet>q.dry).sum()),taxa_negative=int((q.wet<q.dry).sum()),
            taxa_tied=int((q.wet==q.dry).sum()),median_pair_distance_km=float(pairs.distance_km.median()),
            p90_pair_distance_km=float(pairs.distance_km.quantile(.9)),
            median_rain_difference_mm=float(pairs.rain_difference_mm.median()),
            p90_rain_difference_mm=float(pairs.rain_difference_mm.quantile(.9)),
            mean_pair_climate_rms=float(pairs.climate_rms.mean()),design_gate=gate)
        for mode in ("equal_taxon","equal_pair"):rows+=summarize(pairs,mode,gate)
    else:gate=False;support["design_gate"]=False
    out=a.out;out.mkdir(parents=True,exist_ok=False)
    tab=pd.DataFrame(rows,columns=["weight","term","estimate","lo","hi","valid"])
    bal=pd.DataFrame(balance,columns=["axis","before_global_sd","after_global_sd","after_mean_abs_pair_difference_global_sd"])
    tab.to_csv(out/"probability_contrast.csv",index=False);bal.to_csv(out/"balance.csv",index=False)
    (out/"receipt.json").write_text(json.dumps(dict(status="MATCHED_DESIGN_PASS" if gate else "MATCHED_DESIGN_NOT_PASSED",
        support=support,definition="Exact sampled coordinates within taxon; strictly above/below taxon median annual rainfall; no ties. Reciprocal nearest pairs, four other climate axes plus continuous geographic chord, ellipsoidal caliper.",
        primary="equal-taxon wet minus dry proportion of observations whose image-axis angle exceeds 90 degrees",
        limitations="Observed composition, not model predictions, physical posture or causal selection. Conditional fixed-match cluster multiplier intervals, not calibrated confidence coverage. No population census, no outcome-dependent rematching. Geographic blocks used only in uncertainty."
        ),indent=2)+"\n")
    print("MATCH_SUPPORT",json.dumps(support),flush=True)
    print("BALANCE_BEGIN\n"+bal.to_csv(index=False)+"BALANCE_END",flush=True)
    print("CONTRAST_BEGIN\n"+tab.to_csv(index=False)+"CONTRAST_END",flush=True)

if __name__=="__main__":main()
