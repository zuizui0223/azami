"""C: maximal common smoothed phenotype mass and its climate marginals.
Uses a separable product kernel and the adjoint of trilinear deposition.
No geographic aggregation, SDM fit, hard morph classes, or causal claim.
"""
import sys, hashlib, zipfile
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.ndimage import gaussian_filter
from analysis.v5 import part2_unconditioned_niche_phenotype as U
from analysis.v5.part2_phenotype_conditioned_climate import Lattice

G,S,T,R,F,A,N=U.G,U.S,U.T,U.R,U.F,U.A,U.N
OUT=A.ROOT/"part2_common_phenotype_niche"
ARCHIVE=A.ROOT/"private/a_unconditioned_aggregate.zip"
SHA="ccac0c789d45929a450bc61c9acae19c936fd1442e47b3db16981947a3472e0f"
KEY=U.KEY
DOMAINS=("annual3","flowering3")
TOL=1e-8

def slices(a,b):
    lo=np.maximum(a.lo,b.lo);hi=np.minimum(a.hi,b.hi)
    if np.any(lo>=hi):return None
    return (tuple(slice(int(l),int(h)) for l,h in zip(lo-a.lo,hi-a.lo)),
            tuple(slice(int(l),int(h)) for l,h in zip(lo-b.lo,hi-b.lo)))

def overlap(a,b,p,q):
    ix=slices(a,b)
    return 0. if ix is None else float(np.minimum(p[ix[0]],q[ix[1]]).sum())

def adjoint(lattice,ratio):
    # Symmetric Gaussian matrix followed by the transpose of deposition.
    z=gaussian_filter(ratio,sigma=G.H/G.STEP,mode="constant",truncate=4.).ravel()
    v=np.zeros(len(lattice.w))
    for k,factor in lattice.parts:
        v+=z[k]*factor
    assert (v>=-TOL).all() and (v<=1+TOL).all()
    return np.clip(v,0.,1.)

def common(a,b):
    ix=slices(a,b)
    if ix is None:raise ValueError("no_common_trait_mass")
    m=np.minimum(a.p[ix[0]],b.p[ix[1]])
    alpha=float(m.sum())
    if alpha<=TOL:raise ValueError("no_common_trait_mass")
    assert alpha<=1+TOL
    uv=[]
    maxerr=0.
    for L,j in ((a,ix[0]),(b,ix[1])):
        ratio=np.zeros(L.shape,float)
        p=L.p[j]
        ratio[j]=np.divide(m,p,out=np.zeros_like(m),where=p>0)
        maxerr=max(maxerr,float(np.max(np.abs((ratio[j]*p-m)/alpha))))
        assert maxerr<=TOL
        u=adjoint(L,ratio)
        np.testing.assert_allclose(L.w@u,alpha,atol=TOL,rtol=0)
        uv.append(u)
    return alpha,uv[0],uv[1],maxerr

def ess(w,uid):
    w=np.asarray(w,float);w=w/w.sum()
    _,iv=np.unique(uid,return_inverse=True)
    v=np.bincount(iv,weights=w)
    return float(1/(w@w)),float(1/(v@v))

def pack(L,p):
    a=np.sort(p.ravel())[::-1]
    cut=a[np.searchsorted(np.cumsum(a),U.P)]
    m=p>=cut;mass=float(p[m].sum())
    assert cut>0 and U.P-TOL<=mass<=1+TOL
    return (L.lo,L.hi,p,m,int(m.sum()),mass)

def climate_metrics(a,b,u,v,alpha):
    # u,v apply to the original joint, before marginalizing out latent t.
    m=a.smooth(u);n=b.smooth(v)
    ar=a.smooth(1-u);br=b.smooth(1-v)
    np.testing.assert_allclose([m.sum(),n.sum(),ar.sum(),br.sum()],
        [alpha,alpha,1-alpha,1-alpha],atol=TOL,rtol=0)
    error=max(float(np.abs(a.p-m-ar).sum()),float(np.abs(b.p-n-br).sum()))
    assert error<TOL
    p=m/alpha;q=n/alpha
    full_ov=overlap(a,b,a.p,b.p)
    matched=U.geometry(pack(a,p),pack(b,q))
    raw_tv=1-full_ov;tv=matched["TV"]
    lower=max(0.,1-full_ov/alpha)
    upper=min(1.,(raw_tv+1-alpha)/alpha)
    assert lower-TOL<=tv<=upper+TOL
    resid=np.nan;cancellation=np.nan
    if 1-alpha>TOL:
        resid=1-overlap(a,b,ar/(1-alpha),br/(1-alpha))
        cancellation=alpha*tv+(1-alpha)*resid-raw_tv
        assert cancellation>=-TOL
    return dict(raw_overlap=full_ov,raw_TV=raw_tv,trait_overlap=alpha,
                matched_TV=tv,matched_overlap=matched["overlap"],
                lower_bound=lower,upper_bound=upper,
                matched_TV_minus_lower=tv-lower,
                common_mass_weighted_TV=alpha*tv,
                unmatched_TV=resid,triangle_cancellation=cancellation,
                climate_mixture_L1_error=error,
                **{"matched_"+k:x for k,x in matched.items() if k not in ("TV","overlap")})

def reference_lattices(spaces,g,mode,cache=None):
    if cache is not None and mode in cache:return cache[mode]
    obj={k:Lattice(y[g["ix"]],g["weights"][mode]) for k,y in spaces.items()}
    if cache is not None:cache[mode]=obj
    return obj

def fit_pair(meta,spaces,n,i,mode,rep,cache=None):
    a=reference_lattices(spaces,n,mode,cache)
    b=reference_lattices(spaces,i,mode)
    alpha,u,v,err=common(a["trait3"],b["trait3"])
    en,on=ess(a["trait3"].w*u,n["uid"])
    ei,oi=ess(b["trait3"].w*v,i["uid"])
    ans=[]
    for domain in DOMAINS:
        row=climate_metrics(a[domain],b[domain],u,v,alpha)
        ans.append(dict(**meta,weight=mode if rep==-1 else "depth16",
            replicate=rep,domain=domain,status="descriptive",
            reference_records=len(n["ix"]),target_records=len(i["ix"]),
            reference_record_ESS=en,target_record_ESS=ei,
            reference_observer_ESS=on,target_observer_ESS=oi,
            reference_membership_mass=float(a["trait3"].w@u),
            target_membership_mass=float(b["trait3"].w@v),
            exact_matched_trait_marginal_max_error=err,**row))
    return ans

def compare_one(meta,n,i,spaces,user,fold,out,cache=None):
    ok=min(len(n["ix"]),len(i["ix"]))>=20 and min(len(n["users"]),len(i["users"]))>=10
    split=ok and min(len(v) for g in (n,i) for v in g["uf"])>=U.HALF
    draws=U.depth_draws(meta["species"],meta,n,i) if split else None
    supp=dict(**meta,reference_records=len(n["ix"]),target_records=len(i["ix"]),
        reference_observers=len(n["users"]),target_observers=len(i["users"]),
        shared_observers=len(np.intersect1d(n["users"],i["users"])),
        reference_half0=len(n["uf"][0]),reference_half1=len(n["uf"][1]),
        target_half0=len(i["uf"][0]),target_half1=len(i["uf"][1]),
        eligible=ok,split_eligible=split,depth16_eligible=draws is not None,
        status="descriptive" if ok else "insufficient_records_or_observers")
    out["support"].append(supp)
    if not ok:return
    for mode in U.MODES:
        try:
            out["replicates"].extend(fit_pair(meta,spaces,n,i,mode,-1,cache))
        except ValueError as e:
            if "lattice memory gate" not in str(e) and "no_common_trait_mass" not in str(e):raise
            out["failures"].append(dict(**meta,weight=mode,replicate=-1,status=str(e)))
    if draws is not None:
        for r,(a,b) in enumerate(draws):
            try:
                out["replicates"].extend(fit_pair(meta,spaces,U.group(a,user,fold),U.group(b,user,fold),"record",r))
            except ValueError as e:
                if "lattice memory gate" not in str(e) and "no_common_trait_mass" not in str(e):raise
                out["failures"].append(dict(**meta,weight="depth16",replicate=r,status=str(e)))

def species(sp,sn,si,x,t,out):
    frame=pd.concat((sn,si),ignore_index=True);n=len(sn);m=len(si)
    y,z=F.zscale(sn[R.cols()].to_numpy(float),si[R.cols()].to_numpy(float))
    a,b,expl=U.pca3(x,t)
    exp,_=S.B.exposure(frame);assert np.isfinite(exp).all()
    s,u=F.zscale(exp[:n],exp[n:])
    spaces=dict(annual3=np.vstack((a,b)),flowering3=np.vstack((s,u)),trait3=np.vstack((y,z)))
    names,user=np.unique(frame.user_id.astype(str).to_numpy(),return_inverse=True)
    hf=np.array([S.M.fold(v) for v in names]);fold=hf[user]
    native=np.arange(n);intro=np.arange(n,n+m)
    ng=U.group(native,user,fold)
    out["cohort"].append(dict(species=sp,native=n,introduced=m,annual_PC3_fraction=expl))
    cache={}
    for scale,region,continent,mask in S.groups(si):
        meta=dict(species=sp,comparison="introduced_vs_native",scale=scale,region=region,continent=continent)
        compare_one(meta,ng,U.group(intro[mask],user,fold),spaces,user,fold,out,cache)
    del cache
    for scale,region,continent,mask in S.groups(sn):
        if scale!="TDWG3":continue
        meta=dict(species=sp,comparison="native_leave_region_out",scale=scale,region=region,continent=continent)
        compare_one(meta,U.group(native[~mask],user,fold),U.group(native[mask],user,fold),spaces,user,fold,out)
    meta=dict(species=sp,comparison="native_split_observer",scale="all",region="all",continent="all")
    compare_one(meta,U.group(native[fold[:n]==0],user,fold),U.group(native[fold[:n]==1],user,fold),spaces,user,fold,out)
    print(sp,"common phenotype comparisons complete",flush=True)

def consolidate(out):
    d=pd.DataFrame(out["replicates"])
    keys=KEY+["weight","domain"]
    assert not d.duplicated(keys+["replicate"]).any()
    numeric=[k for k in d.select_dtypes(include=np.number).columns if k!="replicate"]
    rows=[]
    for k,g in d.groupby(keys,sort=True,dropna=False):
        expected=U.REPS if k[-2]=="depth16" else 1
        # Never compute a complete replicate mean from an incomplete set.
        if len(g)!=expected:continue
        row=dict(zip(keys,k),replicates=len(g))
        for col in numeric:
            row[col]=float(g[col].mean())
            if k[-2]=="depth16":
                row[col+"_rep_min"]=float(g[col].min())
                row[col+"_rep_max"]=float(g[col].max())
        rows.append(row)
    df=pd.DataFrame(rows)
    complete=df.groupby(KEY).size().rename("space_weight_rows").reset_index()
    df=df.merge(complete,on=KEY,validate="many_to_one")
    summary=[]
    for roster,v in (("all_complete",df),("all_three_weights",df[df.space_weight_rows==6])):
        for k,g in v.groupby(["species","comparison","scale","weight","domain"],sort=True):
            row=dict(zip(["species","comparison","scale","weight","domain"],k),roster=roster,groups=len(g))
            for col in ("raw_TV","trait_overlap","matched_TV","lower_bound","upper_bound",
                "matched_TV_minus_lower","common_mass_weighted_TV","unmatched_TV",
                "triangle_cancellation","reference_record_ESS","target_record_ESS",
                "reference_observer_ESS","target_observer_ESS","matched_HDR_Jaccard",
                "matched_target_shared_volume","matched_reference_shared_volume","matched_volume_ratio"):
                row["mean_"+col]=float(g[col].mean())
                row["median_"+col]=float(g[col].median())
                row["min_"+col]=float(g[col].min())
                row["max_"+col]=float(g[col].max())
            row["positive_bound_groups"]=int((g.lower_bound>0).sum())
            summary.append(row)
    return df,pd.DataFrame(summary)

def replay(df,support):
    assert hashlib.sha256(ARCHIVE.read_bytes()).hexdigest()==SHA
    with zipfile.ZipFile(ARCHIVE) as z:
        assert z.testzip() is None
        old=pd.read_csv(z.open("paired_space_contrasts.csv"),keep_default_na=False,dtype={"region":str,"continent":str})
        old_s=pd.read_csv(z.open("support.csv"),keep_default_na=False,dtype={"region":str,"continent":str})
    cur=pd.DataFrame(support)[old_s.columns]
    pd.testing.assert_frame_equal(cur.sort_values(KEY).reset_index(drop=True),
        old_s.sort_values(KEY).reset_index(drop=True),check_dtype=False)
    joined=df.merge(old,on=KEY+["weight"],how="left",validate="many_to_one",indicator=True)
    assert joined._merge.eq("both").all()
    err_trait=np.abs(joined.trait_overlap-joined.trait3)
    err_env=np.abs(joined.raw_overlap-np.where(joined.domain.eq("annual3"),joined.annual3,joined.flowering3))
    assert err_trait.max()<TOL and err_env.max()<TOL
    # Original A complete roster is mandatory unless explicit numerical failures.
    expected=len(old)*2
    return dict(A_support_rows=len(old_s),A_expected_matched_rows=expected,
        matched_rows=len(df),A_max_trait_overlap_error=float(err_trait.max()),
        A_max_environment_overlap_error=float(err_env.max()))

def self_test():
    # Direct small joint: trait lattice x 2 environmental states.
    a=Lattice(np.array([[0.,0.,0.],[.8,.1,.1],[-.4,.4,.5]]),np.array([.2,.5,.3]))
    b=Lattice(np.array([[0.,0.,0.],[.8,.1,.1],[-.4,.4,.5]]),np.array([.5,.2,.3]))
    alpha,u,v,_=common(a,b)
    ix=slices(a,b);m=np.minimum(a.p[ix[0]],b.p[ix[1]])
    for L,j,weights,codes in ((a,ix[0],u,np.array([0,1,0])),(b,ix[1],v,np.array([1,0,1]))):
        ratio=np.zeros(L.shape)
        ratio[j]=np.divide(m,L.p[j],out=np.zeros_like(m),where=L.p[j]>0)
        joint=np.stack([L.smooth(codes==k) for k in (0,1)])
        np.testing.assert_allclose(joint.sum(0),L.p,atol=1e-12)
        matched=joint*ratio[None,...]/alpha
        np.testing.assert_allclose(matched.sum(0)[j],m/alpha,atol=1e-12)
        np.testing.assert_allclose(matched.sum(axis=(1,2,3)),np.bincount(codes,weights=L.w*weights/alpha),atol=1e-12)
    x=np.array([[0.,0.,0.],[1.,1.,1.],[2.,2.,2.]])
    e=Lattice(x,a.w);f=Lattice(x+1.,b.w)
    d=climate_metrics(e,f,u,v,alpha)
    assert d["lower_bound"]-TOL<=d["matched_TV"]<=d["upper_bound"]+TOL
    alpha,u,v,_=common(a,a)
    np.testing.assert_allclose([alpha,*u,*v],1.,atol=TOL)
    r=climate_metrics(e,e,u,v,alpha)
    assert r["matched_TV"]<TOL
    print("PASS exact adjoint vs explicit small joint, trait equality, climate mixture and TV bounds",flush=True)

def main():
    OUT.mkdir(parents=True,exist_ok=True);T.OUT=OUT
    assert hashlib.sha256(ARCHIVE.read_bytes()).hexdigest()==SHA
    auth=A.authority_source((A.ROOT/"private/authority350.zip").read_bytes())
    wild=pd.read_csv(A.ROOT/"private/focal_wild.csv.gz",dtype={"obs_id":str,"user_id":str},low_memory=False)
    assert len(wild)==297622 and wild.obs_id.is_unique and wild.user_id.notna().all()
    wild["_cell"]=A.angular_cells(wild.latitude,wild.longitude)
    ref_ids=wild.sort_values("obs_id").drop_duplicates(["taxon_name","range_state","_cell","user_id"]).obs_id
    assert len(ref_ids)==144178
    land=A.background_mesh(auth)
    wild,land,_=A.apply_original_five_CHELSA(wild,land,source_meta=Path("analysis/v4/environment_source_metadata.json"),work=A.ROOT/"private/rasters")
    measured=A.load_three_axis(A.ROOT/"private/original-measured.csv.gz")
    wild=wild.drop(columns=[k for k in measured if k!="obs_id"],errors="ignore").merge(measured,on="obs_id",how="left",validate="one_to_one")
    out={k:[] for k in ("cohort","support","replicates","failures")};total=0
    for sp,g in wild.groupby("taxon_name",sort=True):
        env,_=N._background_species_audit(auth,land.dropna(subset=list(N.VARIABLES)),sp,land)
        sn,si,lab,x,t=T.cohort(sp,g.sort_values("obs_id",kind="stable"),env,ref_ids)
        total+=len(sn)+len(si)
        species(sp,sn,si,x,t,out)
    assert total==161089
    df,summary=consolidate(out)
    checks=replay(df,out["support"])
    if not out["failures"]:assert checks["matched_rows"]==checks["A_expected_matched_rows"]
    frames={k:pd.DataFrame(v) for k,v in out.items()}
    if not out["failures"]:frames["failures"]=pd.DataFrame(columns=KEY+["weight","replicate","status"])
    frames.update(comparison=df,summary=summary)
    for k,q in frames.items():
        assert not set(q)&{"obs_id","user_id","latitude","longitude","coordinate","siteid"}
        q.to_csv(OUT/(k+".csv"),index=False)
    T.receipt("receipt",dict(status="COMPLETE" if not out["failures"] else "COMPLETE_WITH_NUMERICAL_GATES",
        cohort=total,bandwidth=G.H,feature_quadrature=G.STEP,depth_reps=U.REPS,
        matched="maximal common smoothed trait mass; not reweighted trait-center KDE",
        no_background_correction=True,no_annual_core_selection=True,
        no_geographic_grid_weight=True,aggregate_only=True,no_pvalues=True,
        failures=len(out["failures"]),**checks))
    print(df[(df.scale=="all")][KEY+["weight","domain","trait_overlap","raw_TV","matched_TV","lower_bound"]].to_string(index=False),flush=True)
    print(summary[(summary.scale=="TDWG3")&(summary.roster=="all_three_weights")][["species","comparison","weight","domain","groups","mean_raw_TV","mean_matched_TV","mean_lower_bound"]].to_string(index=False),flush=True)

if __name__=="__main__":
    if "--self-test" in sys.argv:self_test()
    else:main()
