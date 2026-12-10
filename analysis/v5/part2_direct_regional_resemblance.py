"""Direct comparisons of whole botanical-region raw phenotypic distributions.
One fixed descriptive extension; no geographic cells, no model or selection test."""
import sys
from itertools import combinations
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import wasserstein_distance
from analysis.v5 import part2_raw_coordinate_distance as G

S,T,R,F,A,N=G.S,G.T,G.R,G.F,G.A,G.N
OUT=A.ROOT/"part2_direct_regional_resemblance"
MIN_RECORDS=20
MIN_OBSERVERS=10
HALF=8
REPS=4
ABINS=np.array([0.,.25,.5,1.,2.,np.inf])
LABELS=G.LABELS
SUBS=G.SUBS

def compact_lattice(y,w):
    a=G.lattice(y,w)
    out=[(lo,hi,p.astype(np.float32)) for lo,hi,p in a]
    np.testing.assert_allclose([p.sum(dtype=np.float64) for _,_,p in out],1.,atol=2e-7)
    return out

def overlap(a,b):
    lo=np.maximum(a[0],b[0]);hi=np.minimum(a[1],b[1])
    if (lo>=hi).any():return 0.
    ia=tuple(slice(int(l),int(h)) for l,h in zip(lo-a[0],hi-a[0]))
    ib=tuple(slice(int(l),int(h)) for l,h in zip(lo-b[0],hi-b[0]))
    val=float(np.minimum(a[2][ia],b[2][ib]).sum(dtype=np.float64))
    assert -2e-7<=val<=1+2e-7
    return float(np.clip(val,0,1))

def seven_tv(a,b):
    v=1-np.array([overlap(x,y) for x,y in zip(a,b)])
    for i,q in enumerate(SUBS):
        for j,s in enumerate(SUBS):
            if set(q)<set(s):assert v[i]<=v[j]+3e-7
    return v

def regions(sp,ra,frame,x,s,y,out):
    ans=[]
    for scale,k,par,mask in S.groups(frame):
        if scale!="TDWG3":continue
        ix=np.flatnonzero(mask);f=frame.iloc[ix]
        u=f.user_id.astype(str).to_numpy();users=np.unique(u)
        fold=np.array([S.M.fold(z) for z in u])
        uf=[np.unique(u[fold==h]) for h in (0,1)]
        ok=len(ix)>=MIN_RECORDS and len(users)>=MIN_OBSERVERS
        split_ok=ok and min(map(len,uf))>=HALF
        meta=dict(species=sp,range_state=ra,region=k,continent=par,records=len(ix),
            observers=len(users),observers_half0=len(uf[0]),observers_half1=len(uf[1]),
            eligible=ok,depth16_eligible=split_ok)
        out.append(meta)
        if not ok:continue
        groups={}
        for j,v in enumerate(u):groups.setdefault(v,[]).append(j)
        ans.append(dict(**meta,uid=u,users=users,uf=uf,groups=groups,y=y[ix],
            x=x[ix],s=s[ix],mean_unit=G.unit(G.coords(f)).mean(0)))
    return ans

def sample16(a,seed):
    rng=np.random.default_rng(seed)
    us=np.concatenate([rng.choice(v,HALF,replace=False) for v in a["uf"]])
    ix=np.array([rng.choice(a["groups"][v]) for v in us])
    assert len(np.unique(a["uid"][ix]))==2*HALF
    return ix

def pair_context(sp,a,b):
    if a["range_state"]==b["range_state"]:
        pair_type="NN" if a["range_state"]=="native" else "II"
    else:pair_type="NI"
    d=float(R.km(np.sqrt(np.clip(2-2*a["mean_unit"]@b["mean_unit"],0,4))))
    annual=float(np.mean([wasserstein_distance(a["x"][:,k],b["x"][:,k]) for k in range(a["x"].shape[1])]))
    flowering=float(np.mean([wasserstein_distance(a["s"][:,k],b["s"][:,k]) for k in range(a["s"].shape[1])]))
    return dict(species=sp,pair_type=pair_type,region_a=a["region"],region_b=b["region"],
        range_a=a["range_state"],range_b=b["range_state"],continent_a=a["continent"],continent_b=b["continent"],
        records_a=a["records"],records_b=b["records"],observers_a=a["observers"],observers_b=b["observers"],
        shared_observers=len(np.intersect1d(a["users"],b["users"])),
        split_eligible=a["depth16_eligible"] and b["depth16_eligible"],
        geo_km=d,annual_W1=annual,flowering_W1=flowering,
        geo_band=int(G.band(d)),annual_band=int(np.searchsorted(ABINS[1:],annual,side="right")))

def meansq(ma,mb):
    d=(ma-mb)**2
    return np.array([d[list(q)].sum() for q in SUBS])

def rows(sp,r):
    # All context and comparison eligibility fixed before looking at traits.
    pairs=[(i,j,pair_context(sp,r[i],r[j])) for i,j in combinations(range(len(r)),2)]
    out=[]
    for mode in ("record","observer"):
        for a in r:
            w=G.weight(a["uid"],mode);a["lat"]=compact_lattice(a["y"],w)
            a["mu"]=w@a["y"];a["ess"]=1/(w@w)
            a["split"],_=G.split(a["y"],a["uid"],w)
        for i,j,p in pairs:
            a,b=r[i],r[j]
            tv=seven_tv(a["lat"],b["lat"]);ms=meansq(a["mu"],b["mu"])
            cp=np.full(len(SUBS),np.nan)
            if p["split_eligible"]:
                assert a["split"] is not None and b["split"] is not None
                z=a["split"]-b["split"];cp=(z[0]*z[1]).sum(1)
            for k,t in enumerate(LABELS):
                out.append(dict(**p,weight=mode,subset=t,TV=tv[k],overlap=1-tv[k],
                    mean_separation_sq=ms[k],ESS_a=a["ess"],ESS_b=b["ess"],
                    split_crossproduct=cp[k],depth_replicate_min=np.nan,depth_replicate_max=np.nan))
        for a in r:
            for key in ("lat","mu","ess","split"):del a[key]
        print(sp,mode,len(pairs),"region pairs",flush=True)
    fixed=[(i,j,p) for i,j,p in pairs if p["split_eligible"]]
    if fixed:
        vals=np.empty((REPS,len(fixed),len(SUBS)));ms=np.empty_like(vals)
        for h in range(REPS):
            for a in r:
                if not a["depth16_eligible"]:continue
                ix=sample16(a,S.stable_seed(sp,a["range_state"],a["region"],"depth16",h))
                a["lat"]=compact_lattice(a["y"][ix],np.ones(2*HALF)/(2*HALF))
                a["mu"]=a["y"][ix].mean(0)
            for k,(i,j,p) in enumerate(fixed):
                vals[h,k]=seven_tv(r[i]["lat"],r[j]["lat"])
                ms[h,k]=meansq(r[i]["mu"],r[j]["mu"])
            for a in r:
                if a["depth16_eligible"]:del a["lat"],a["mu"]
        for j,(_,_,p) in enumerate(fixed):
            for k,t in enumerate(LABELS):
                tv=float(vals[:,j,k].mean())
                out.append(dict(**p,weight="depth16",subset=t,TV=tv,overlap=1-tv,
                    mean_separation_sq=float(ms[:,j,k].mean()),ESS_a=2*HALF,ESS_b=2*HALF,
                    split_crossproduct=np.nan,depth_replicate_min=float(vals[:,j,k].min()),
                    depth_replicate_max=float(vals[:,j,k].max())))
    return out

def summary(d):
    out=[]
    for support in ("all","split_eligible"):
        f=d if support=="all" else d[d.split_eligible]
        for scale,columns in (("all",[]),("geo",["geo_band"]),("geo_annual",["geo_band","annual_band"])):
            key=["species","weight","subset","pair_type"]+columns
            for g,q in f.groupby(key,sort=True):
                endpoints=set(zip(q.range_a,q.region_a))|set(zip(q.range_b,q.region_b))
                p=dict(zip(key,g))
                p.update(support=support,scale=scale,regions=len(endpoints),pairs=len(q),
                         geo_band=p.get("geo_band",-1),annual_band=p.get("annual_band",-1),
                         status="descriptive" if len(q)>=20 and len(endpoints)>=8 else "insufficient_support")
                for k in ("TV","overlap","geo_km","annual_W1","flowering_W1","ESS_a","ESS_b",
                          "records_a","records_b","observers_a","observers_b","shared_observers",
                          "mean_separation_sq","split_crossproduct","depth_replicate_min","depth_replicate_max"):
                    p["mean_"+k]=float(q[k].mean())
                out.append(p)
    return pd.DataFrame(out)

def compare(s):
    key=["species","weight","subset","support","scale","geo_band","annual_band"]
    n=s[s.pair_type=="NN"].drop(columns="pair_type")
    i=s[s.pair_type=="II"].drop(columns="pair_type")
    z=n.merge(i,on=key,suffixes=("_NN","_II"),how="outer",validate="one_to_one")
    z["status"]=np.where((z.status_NN=="descriptive")&(z.status_II=="descriptive"),"common_support_descriptive","insufficient_common_support")
    for k in [v for v in n if v.startswith("mean_")]:z["delta_"+k]=z[k+"_II"]-z[k+"_NN"]
    return z

def common_summary(z):
    rows=[]
    q=z[(z.scale=="geo_annual")&(z.status=="common_support_descriptive")]
    for g,f in q.groupby(["species","weight","subset","support"],sort=True):
        row=dict(zip(["species","weight","subset","support"],g),bins=len(f),
            pairs_NN=int(f.pairs_NN.sum()),pairs_II=int(f.pairs_II.sum()))
        for k in ("TV","split_crossproduct","geo_km","annual_W1","flowering_W1","mean_separation_sq","ESS_a","ESS_b"):
            for a in ("NN","II"):row[f"mean_{k}_{a}"]=float(f[f"mean_{k}_{a}"].mean())
            row[f"delta_{k}"]=row[f"mean_{k}_II"]-row[f"mean_{k}_NN"]
        rows.append(row)
    return pd.DataFrame(rows)

def delete_continent(d,comparison):
    # Keep exactly the original supported joint bins. If a deletion loses
    # any bin's support, report it as unavailable rather than changing the
    # estimand or averaging the surviving bins.
    key=["species","weight","subset","support","geo_band","annual_band"]
    base=comparison[(comparison.scale=="geo_annual")&(comparison.status=="common_support_descriptive")][key]
    if base.empty:return pd.DataFrame(columns=key[:4]+["omitted_continent","original_bins","retained_bins","delta_TV","delta_split_crossproduct","status"])
    result=[]
    for sp,g in d.groupby("species",sort=True):
        original=base[base.species==sp]
        if original.empty:continue
        for continent in sorted(set(g.continent_a)|set(g.continent_b)):
            q=g[(g.continent_a!=continent)&(g.continent_b!=continent)]
            if q.empty:continue
            a=compare(summary(q))
            a=a[a.scale=="geo_annual"][key+["status","delta_mean_TV","delta_mean_split_crossproduct"]]
            check=original.merge(a,on=key,how="left",validate="one_to_one")
            for k,z in check.groupby(key[:4],sort=True):
                ok=z.status=="common_support_descriptive"
                good=bool(ok.all())
                result.append(dict(zip(key[:4],k),omitted_continent=continent,
                    original_bins=len(z),retained_bins=int(ok.sum()),
                    delta_TV=float(z.delta_mean_TV.mean()) if good else np.nan,
                    delta_split_crossproduct=float(z.delta_mean_split_crossproduct.mean()) if good else np.nan,
                    status="same_bins_descriptive" if good else "insufficient_same_bins"))
    return pd.DataFrame(result)

def self_test():
    G.self_test()
    rng=np.random.default_rng(42);y=rng.normal(size=(16,3));w=np.ones(16)/16
    a=compact_lattice(y,w)
    np.testing.assert_allclose(seven_tv(a,a),0,atol=2e-7)
    b=compact_lattice(y+.8,w);v=seven_tv(a,b)
    assert v[-1]>=max(v[:3])-3e-7
    a={"uf":[np.array([str(i) for i in range(8)]),np.array([str(i) for i in range(8,16)])],
       "groups":{str(i):[i] for i in range(16)},"uid":np.arange(16).astype(str)}
    assert len(np.unique(sample16(a,123)))==16
    np.testing.assert_array_equal(np.sort(sample16(a,123)),np.arange(16))
    print("PASS direct regional marginal overlap and fixed observer-depth identities",flush=True)

def main():
    OUT.mkdir(parents=True,exist_ok=True);T.OUT=OUT
    auth=A.authority_source((A.ROOT/"private/authority350.zip").read_bytes())
    wild=pd.read_csv(A.ROOT/"private/focal_wild.csv.gz",dtype={"obs_id":str,"user_id":str},low_memory=False)
    assert len(wild)==297622 and wild.obs_id.is_unique and wild.user_id.notna().all()
    # Only the original climate-reference replay uses historical cell keys.
    wild["_cell"]=A.angular_cells(wild.latitude,wild.longitude)
    ref_ids=wild.sort_values("obs_id").drop_duplicates(["taxon_name","range_state","_cell","user_id"]).obs_id
    assert len(ref_ids)==144178
    land=A.background_mesh(auth)
    wild,land,_=A.apply_original_five_CHELSA(wild,land,source_meta=Path("analysis/v4/environment_source_metadata.json"),work=A.ROOT/"private/rasters")
    measured=A.load_three_axis(A.ROOT/"private/original-measured.csv.gz")
    wild=wild.drop(columns=[k for k in measured if k!="obs_id"],errors="ignore").merge(measured,on="obs_id",how="left",validate="one_to_one")
    support=[];result=[];total=0
    for sp,g in wild.groupby("taxon_name",sort=True):
        env,_=N._background_species_audit(auth,land.dropna(subset=list(N.VARIABLES)),sp,land)
        sn,si,lab,x,t=T.cohort(sp,g.sort_values("obs_id",kind="stable"),env,ref_ids)
        total+=len(sn)+len(si);y,z=F.zscale(sn[R.cols()].to_numpy(float),si[R.cols()].to_numpy(float))
        exposure,_=S.B.exposure(pd.concat((sn,si),ignore_index=True))
        assert np.isfinite(exposure).all()
        s,u=F.zscale(exposure[:len(sn)],exposure[len(sn):])
        rr=regions(sp,"native",sn,x,s,y,support)+regions(sp,"introduced",si,t,u,z,support)
        result.extend(rows(sp,rr))
        pd.DataFrame(support).to_csv(OUT/"region_support.csv",index=False)
        pd.DataFrame(result).to_csv(OUT/"regional_pairs.csv",index=False)
    assert total==161089
    d=pd.DataFrame(result)
    assert not d.duplicated(["species","range_a","region_a","range_b","region_b","weight","subset"]).any()
    np.testing.assert_allclose(d.TV+d.overlap,1.,atol=1e-10)
    ss=summary(d);ss.to_csv(OUT/"pair_summary.csv",index=False)
    cc=compare(ss);cc.to_csv(OUT/"within_range_comparison.csv",index=False)
    cs=common_summary(cc);cs.to_csv(OUT/"common_bins_summary.csv",index=False)
    delete_continent(d,cc).to_csv(OUT/"delete_continent.csv",index=False)
    T.receipt("receipt",dict(status="COMPLETE",cohort=total,region_unit="TDWG3 botanical polygons",
        no_geographic_grid_aggregation=True,full_raw_observations=True,
        weights=["record","observer","depth16"],depth_per_half=HALF,depth_replicates=REPS,
        bandwidth=G.H,feature_quadrature=G.STEP,
        geo_bins=list(map(str,G.BINS)),annual_bins=list(map(str,ABINS)),
        comparison="descriptive common bins, no fitted model or P-values",raw_export=False))
    print(pd.DataFrame(support).groupby(["species","range_state"])[["records","eligible","depth16_eligible"]].sum().to_string(),flush=True)
    print(cs[cs.subset=="chroma+angle+outline"].to_string(index=False) if len(cs) else "NO COMMON BINS",flush=True)

if __name__=="__main__":
    if "--self-test" in sys.argv:self_test()
    else:main()
