"""All-axis/all-trait direct matched phenotype composition.
Exact PR197 annual-rain/angle-90 replay gate. No model fitting or grid aggregation.
"""
import argparse,json
from pathlib import Path
import numpy as np
import pandas as pd
from analysis.v5 import v143_orientation_probability as P
from analysis.v5 import v143_wet_dry_matched as M
from analysis.v5.v143_r2_all_trait_distributions import Q,TRAITS
from analysis.v5.probability_distribution_pilot import cuts

AXES=tuple(P.B.AXES)
WEIGHTS=("equal_taxon","equal_pair")
NBOOT=M.NBOOT
SEED=M.SEED

def site_values(geo,x,V):
    geo=np.asarray(geo,float).copy()
    geo[:,1]=(geo[:,1]+180)%360-180
    geo[np.abs(geo[:,0])==90,1]=0
    loc,iv,n=np.unique(geo,axis=0,return_inverse=True,return_counts=True)
    agg=lambda a:np.column_stack([np.bincount(iv,weights=a[:,j])/n for j in range(a.shape[1])])
    mu=agg(x);v=agg(V)
    np.testing.assert_allclose(x,mu[iv],atol=1e-8,rtol=0)
    # Last column is the old 90-degree event, distinct from native deciles.
    oldloc,oldmu,oldp,oldn=M.sites(geo,x,V[:,-1])
    np.testing.assert_array_equal(loc,oldloc);np.testing.assert_array_equal(n,oldn)
    np.testing.assert_allclose(mu,oldmu,rtol=0,atol=1e-12)
    np.testing.assert_allclose(v[:,-1],oldp,rtol=0,atol=1e-12)
    return loc,mu,v,n

def pair_moments(meta,lo,hi,weight,wb,wc):
    count=meta.groupby("taxon").taxon.transform("size").to_numpy()
    w=np.ones(len(meta)) if weight=="equal_pair" else 1/count
    a,b=meta.block_a.to_numpy(int),meta.block_b.to_numpy(int)
    cl=meta.cluster.to_numpy(int)
    keys,ix=np.unique(np.column_stack([cl,np.minimum(a,b),np.maximum(a,b)]),axis=0,return_inverse=True)
    den=np.bincount(ix,weights=w)
    diff=hi-lo
    num=np.column_stack([np.bincount(ix,weights=w*diff[:,j]) for j in range(diff.shape[1])])
    point=num.sum(0)/den.sum()
    low=w@lo/w.sum();high=w@hi/w.sum()
    np.testing.assert_allclose(point,high-low,atol=1e-12)
    boot=np.empty((len(wb),diff.shape[1]))
    for s in range(0,len(wb),64):
        t=min(len(wb),s+64)
        z=wc[s:t,keys[:,0]]*np.sqrt(wb[s:t,keys[:,1]]*wb[s:t,keys[:,2]])
        boot[s:t]=(z@num)/(z@den)[:,None]
    assert np.isfinite(boot).all()
    return low,high,point,boot

def build_axis(data,axis,sd):
    order=[axis]+[i for i in range(5) if i!=axis]
    frames=[];ls=[];hs=[];before=[];nmatch=0;npair=0;ties=0;nsites=0
    candidate_sites=0;records=0;any_taxa=0
    for k,cluster,loc,x,v,n in data:
        low,high,a,b=M.match(loc,x[:,order])
        nsites+=len(loc);ties+=len(loc)-len(low)-len(high)
        npair+=len(a);any_taxa+=bool(len(a))
        if len(a)<M.MIN_PAIRS:continue
        nmatch+=1;candidate_sites+=len(low)+len(high)
        records+=int(n[a].sum()+n[b].sum())
        ba,bb=P.F.block(loc[a]),P.F.block(loc[b])
        chord=np.linalg.norm(P.F.unit(loc[a])-P.F.unit(loc[b]),axis=1)
        km=2*P.F.EARTH*np.arcsin(np.clip(chord/2,0,1))
        delta=x[b]-x[a];rms=np.sqrt(np.mean(delta[:,order[1:]]**2,axis=1))
        assert np.all(delta[:,axis]>0)
        assert np.all(km<=M.GEO_KM+1e-8) and np.all(rms<=M.ANALOGUE_RMS+1e-8)
        meta=dict(taxon=k,cluster=cluster,block_a=ba,block_b=bb,distance_km=km,
                  focal_difference_z=delta[:,axis],focal_difference_raw=delta[:,axis]*sd[axis],climate_rms=rms)
        meta.update({f"diff_{h}":delta[:,h] for h in order[1:]})
        frames.append(pd.DataFrame(meta));ls.append(v[a]);hs.append(v[b])
        before.append({f"diff_{h}":float(x[high,h].mean()-x[low,h].mean()) for h in order[1:]})
    support=dict(axis=AXES[axis],candidate_taxa=len(data),exact_taxon_locations=nsites,
        median_ties=ties,taxa_any_reciprocal_pair=any_taxa,all_reciprocal_pairs=npair,
        matched_taxa=nmatch,matched_pairs=sum(len(f) for f in frames),matched_observations=records,
        matched_fraction_of_qualifying_candidates=(2*sum(len(f) for f in frames)/candidate_sites if candidate_sites else 0),
        focal_global_sd=float(sd[axis]),gate=False)
    if not frames:return None,None,None,support,[]
    meta=pd.concat(frames,ignore_index=True);low=np.vstack(ls);high=np.vstack(hs)
    q=meta.groupby("taxon").mean(numeric_only=True);b=pd.DataFrame(before)
    bal=[]
    for h in order[1:]:
        col=f"diff_{h}"
        bal.append(dict(focal_axis=AXES[axis],matched_axis=AXES[h],
            before_global_sd=float(b[col].mean()),after_global_sd=float(q[col].mean()),
            after_mean_abs_pair_difference_global_sd=float(meta.assign(ab=meta[col].abs()).groupby("taxon").ab.mean().mean())))
    imbalance=max(abs(v["after_global_sd"]) for v in bal)
    nb=len(np.unique(np.r_[meta.block_a,meta.block_b]));nc=meta.cluster.nunique()
    gate=bool(nmatch>=M.MIN_TAXA and nb>=M.MIN_BLOCKS and nc>=M.MIN_CLUSTERS and imbalance<=M.BALANCE)
    support.update(gate=gate,geographic_blocks=nb,taxonomic_clusters=int(nc),max_abs_balance=imbalance,
        median_pair_distance_km=float(meta.distance_km.median()),
        p90_pair_distance_km=float(meta.distance_km.quantile(.9)),
        median_focal_difference_z=float(meta.focal_difference_z.median()),
        p90_focal_difference_z=float(meta.focal_difference_z.quantile(.9)),
        median_focal_difference_raw=float(meta.focal_difference_raw.median()),
        p90_focal_difference_raw=float(meta.focal_difference_raw.quantile(.9)),
        mean_pair_climate_rms=float(meta.climate_rms.mean()))
    return meta,low,high,support,bal

def selftest():
    M.selftest()
    geo=np.array([[0,0],[0,0],[.01,0],[1,1]])
    x=np.zeros((4,5));x[2,0]=1
    v=np.array([[0.,0.],[1.,1.],[1.,1.],[0.,0.]])
    loc,mu,z,n=site_values(geo,x,v)
    assert len(loc)==3 and n[0]==2
    np.testing.assert_allclose(z[0],[.5,.5])
    meta=pd.DataFrame(dict(taxon=[0,0,1,1],cluster=[0,0,1,1],block_a=[0,1,2,3],block_b=[0,1,2,3]))
    rng=np.random.default_rng(9)
    a=np.zeros((4,2));b=np.ones((4,2))
    lo,hi,delta,boot=pair_moments(meta,a,b,"equal_taxon",rng.exponential(size=(199,162)),rng.exponential(size=(199,2)))
    np.testing.assert_allclose(lo,0,atol=1e-12);np.testing.assert_allclose(hi,1,atol=1e-12)
    np.testing.assert_allclose(delta,1,atol=1e-12);np.testing.assert_allclose(boot,1,atol=1e-12)
    print("PASS exact site adapter and shared matched moments",flush=True)

def main():
    p=argparse.ArgumentParser()
    p.add_argument("--self-test",action="store_true")
    for k in ("source","receipt","out"):p.add_argument("--"+k,type=Path)
    a=p.parse_args()
    if a.self_test:selftest();return
    B=P.B;J=P.J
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
    Y=d[list(B.PHENOTYPE)].to_numpy(float)
    assert np.isfinite(Y).all() and int((Y[:,0]>90).sum())==48975
    ew=1/np.bincount(g)[g]
    native=cuts(Y,Q,ew)
    terms=[];vv=[]
    for j,trait in enumerate(TRAITS):
        terms.append(dict(trait=trait,endpoint="continuous_mean_z",quantile=None,cutoff=None,units="trait_SD"))
        vv.append((Y[:,j]-center[5+j])/sd[5+j])
        for i,q in enumerate(Q):
            terms.append(dict(trait=trait,endpoint="exceedance_probability",quantile=float(q),
                cutoff=float(native[i,j]),units="probability"))
            vv.append((Y[:,j]>=native[i,j]).astype(float))
    assert len(terms)==30
    V=np.column_stack([*vv,(Y[:,0]>90).astype(float)])
    data=[]
    for k in range(len(keys)):
        ix=np.flatnonzero(g==k)
        loc,mu,v,n=site_values(geo[ix],x[ix],V[ix])
        data.append((k,int(cl[ix[0]]),loc,mu,v,n))
    assert sum(len(row[2]) for row in data)==155664
    rng=np.random.default_rng(SEED)
    wb=rng.exponential(size=(NBOOT,162));wc=rng.exponential(size=(NBOOT,int(cl.max()+1)))
    support=[];balance=[];pending=[];replay=None
    for j,axis in enumerate(AXES):
        meta,lo,hi,s,bal=build_axis(data,j,sd)
        support.append(s);balance.extend(bal)
        print("MATCH_AXIS",json.dumps(s),flush=True)
        if j==0:
            assert (s["matched_taxa"],s["matched_pairs"],s["matched_observations"],s["geographic_blocks"],s["taxonomic_clusters"])==(53,3871,7805,31,16)
            assert s["gate"]
            old=meta.assign(dry=lo[:,-1],wet=hi[:,-1])
            ref=[.28917304191509663,.3017839407954382,.012610898880341368,
                 .30360371996900026,.3083613192112288,.004757599242228536]
            oldrows=M.summarize(old,"equal_taxon",True)+M.summarize(old,"equal_pair",True)
            np.testing.assert_allclose([r["estimate"] for r in oldrows],ref,atol=1e-10,rtol=0)
            np.testing.assert_allclose([oldrows[2]["lo"],oldrows[2]["hi"],oldrows[5]["lo"],oldrows[5]["hi"]],
                [-.0338813991471324,.08817094608201635,-.027119698294123088,.029062368345332965],atol=1e-10,rtol=0)
            replay=dict(original_six_points_reproduced=True,original_four_difference_limits_reproduced=True,matched_taxa=53,matched_pairs=3871)
        for weight in WEIGHTS:
            if meta is None:
                low=high=point=np.full(30,np.nan);boot=None
            else:
                low,high,point,boot=pair_moments(meta,lo[:,:30],hi[:,:30],weight,wb,wc)
            pending.append(dict(axis=axis,weight=weight,gate=s["gate"],low=low,high=high,point=point,boot=boot))
    assert replay is not None
    rows=[]
    for weight in WEIGHTS:
        batch=[z for z in pending if z["weight"]==weight]
        qualified=[z for z in batch if z["gate"]]
        # Shared descriptive envelope over ALL supported axis x trait x endpoint
        # differences; retain unsupported design cells, do not select effects.
        if qualified:
            dev=np.concatenate([z["boot"]-z["point"][None,:] for z in qualified],axis=1)
            scales=np.std(dev,axis=0,ddof=1);nz=scales>1e-12
            crit=float(np.quantile(np.max(abs(dev[:,nz]/scales[nz]),axis=1),.95)) if nz.any() else np.nan
        else:crit=np.nan
        for z in batch:
            if z["gate"]:
                ci=np.quantile(z["boot"],[.025,.975],axis=0)
                width=crit*np.std(z["boot"],axis=0,ddof=1)
            else:
                ci=np.full((2,30),np.nan);width=np.full(30,np.nan)
            for j,t in enumerate(terms):
                rows.append(dict(axis=z["axis"],weight=weight,**t,design_gate=z["gate"],
                    low=float(z["low"][j]),high=float(z["high"][j]),estimate=float(z["point"][j]),
                    lo=float(ci[0,j]),hi=float(ci[1,j]),
                    conditional_band_lo=float(z["point"][j]-width[j]),
                    conditional_band_hi=float(z["point"][j]+width[j]),valid=NBOOT if z["gate"] else 0))
    assert len(rows)==300
    a.out.mkdir(parents=True,exist_ok=False)
    for name,rr in (("effects",rows),("support",support),("balance",balance)):
        pd.DataFrame(rr).to_csv(a.out/(name+".csv"),index=False)
    rec=dict(status="ALL_TRAIT_MATCHED_R2_COMPLETE",records=len(d),taxa=len(keys),
        axes=list(AXES),traits=list(TRAITS),replay=replay,replicates=NBOOT,
        source="authenticated original S1",definition="within-taxon sampled-site median split per focal climate; reciprocal nonreplacement exact-coordinate matching on four other axes and continuous geography, PR197 gates",
        limits="Conditional matched design intervals and descriptive max-deviation envelopes, not calibrated confidence or causal inference. Native reference cutpoints, local overlap support only, no species-mean comparison or model fit.",
        aggregate_only=True)
    (a.out/"receipt.json").write_text(json.dumps(rec,indent=2)+"\n")
    print("MATCHED_EFFECTS_BEGIN\n"+pd.DataFrame(rows).to_csv(index=False)+"MATCHED_EFFECTS_END",flush=True)
    print("MATCHED_BALANCE_BEGIN\n"+pd.DataFrame(balance).to_csv(index=False)+"MATCHED_BALANCE_END",flush=True)
    print("RECEIPT",json.dumps(rec),flush=True)

if __name__=="__main__":main()
