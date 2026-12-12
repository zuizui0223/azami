"""Fixed within-component coefficient uncertainty with geographic/observer cluster scores."""
import hashlib,json,sys
from zipfile import ZipFile
import numpy as np
import pandas as pd
from scipy.stats import t as student
from analysis.v5 import part2_disjunct_within_between as P
from analysis.v5.part2_disjunct_within_between import (
    AXES,TRAITS,LEVELS,TOL,ROOT,DISTANCES,PR273,SHA273,PR218,SHA218,
    PR275,SHA275,EPT,CASEKEY,endpoints,coefficients,wgt,summarize_partition,
    occupied_components,profiles,group_center,fit_centered,ess
)
OUT=ROOT/"part2_disjunct_association_uncertainty"
PR277=ROOT/"private/pr277_reference.zip"
SHA277="cfbf51f619d6ed1c0ae36764a01cca6b74b7885e8758046f37297446405d0570"
METHODS=("observer","block10","two_way10","block20","two_way20")
TERMS=[(a,t,l) for a in AXES for t,l in EPT]
DIM=len(TERMS)
MEAN=np.array([l=="mean" for a,t,l in TERMS])
CASE=CASEKEY+["case_type"]
FIXED=("full","supported","equal_supported","full_minus_largest")

def load_benchmark():
    assert hashlib.sha256(PR277.read_bytes()).hexdigest()==SHA277
    with ZipFile(PR277) as z:
        assert z.testzip() is None
        assert json.load(z.open("receipt.json"))["source"]==161089
        return {k:pd.read_csv(z.open(k+".csv")) for k in ("coverage","components","partial","support","slopes")}

def cluster_scores(score,w,labels):
    ids,k=np.unique(labels,return_inverse=True)
    G=len(ids);mass=np.bincount(k,weights=w,minlength=G)
    s=np.zeros((G,score.shape[1]))
    np.add.at(s,k,score)
    # Small-cluster correction applied separately to each arm.
    if G>1:s*=np.sqrt(G/(G-1))
    else:s[:]=np.nan
    return dict(ids=ids,s=s,n=G,eff=ess(mass))

def fit(x,y,u,lab,good,mask,mode,equal,blocks,nu):
    retained=int(mask.sum())
    info=dict(records=retained,observers=len(np.unique(u[mask])),
              components=len(np.unique(lab[mask])),supported_components=len(set(lab[mask])&good))
    res=dict(beta=None,clusters={},info=info,status="insufficient_records_or_observers")
    if retained<100 or info["observers"]<20:return res
    x,y,u,lab=x[mask],y[mask],u[mask],lab[mask]
    ids,k=np.unique(lab,return_inverse=True)
    if equal:
        w=np.zeros(len(u))
        for g in range(len(ids)):
            keep=k==g;w[keep]=wgt(u[keep],mode)/len(ids)
    else:w=wgt(u,mode)
    m=np.bincount(k,weights=w,minlength=len(ids))
    X=group_center(x,w,k,m);Y=group_center(y,w,k,m)
    b,rank,cond=fit_centered(X,Y,w)
    p,_,_=coefficients(x,y,w)
    info.update(within_rank=rank,within_condition=cond,record_ess=ess(w),
                observer_ess=ess(np.bincount(np.unique(u,return_inverse=True)[1],weights=w)))
    res["status"]="descriptive" if b is not None and p is not None else "rank_or_condition_failure"
    if b is None:return res
    # QR-based inverse to avoid squaring condition number in the solve.
    root=np.sqrt(w);q,r=np.linalg.qr(X*root[:,None],mode="reduced")
    influence=np.linalg.solve(r,q.T).T*root[:,None]
    residual=Y-X@b
    score=(influence[:,:,None]*residual[:,None,:]).reshape(len(w),DIM)
    np.testing.assert_allclose(score.sum(0),0,atol=1e-7)
    res["beta"]=b.ravel()
    res["clusters"]["observer"]=cluster_scores(score,w,u)
    for d in (10,20):
        g=blocks[d][mask]
        res["clusters"][f"block{d}"]=cluster_scores(score,w,g)
        res["clusters"][f"intersection{d}"]=cluster_scores(score,w,g.astype(np.int64)*nu+u)
    return res

def gate(c,name):
    if c is None:return False
    if name=="observer":return c["n"]>=20 and c["eff"]>=20-1e-9
    if name.startswith("block"):return c["n"]>=10 and c["eff"]>=5-1e-9
    return c["n"]>=2

def variance(a,b=None):
    # Contrast: sum signed arm influence by shared cluster ID; retain covariance.
    if b is None:return np.sum(a["s"]**2,axis=0)
    _,i=np.unique(np.r_[a["ids"],b["ids"]],return_inverse=True)
    z=np.zeros((int(i.max())+1,a["s"].shape[1]))
    np.add.at(z,i[:a["n"]],-a["s"]);np.add.at(z,i[a["n"]:],b["s"])
    return np.sum(z*z,axis=0)

def method_variance(method,arms):
    if any(a["beta"] is None for a in arms):
        return None,None,"coefficient_unavailable"
    names=[method] if not method.startswith("two_way") else ["observer",f"block{method[-2:]}",f"intersection{method[-2:]}"]
    if not all(gate(a["clusters"].get(n),n) for a in arms for n in names):
        return None,None,"cluster_support_failure"
    v=[variance(*[a["clusters"][n] for a in arms]) for n in names]
    var=v[0] if len(v)==1 else v[0]+v[1]-v[2]
    df=min(a["clusters"][n]["n"]-1 for a in arms for n in names if not n.startswith("intersection"))
    return var,df,"available"

def holm(p):
    # All family members count, including failed estimates as p=1 for adjustment.
    q=np.where(np.isfinite(p),p,1.)
    order=np.argsort(q,kind="stable")
    h=np.maximum.accumulate(q[order]*(len(q)-np.arange(len(q))))
    out=np.empty(len(q));out[order]=np.minimum(h,1.)
    out[~np.isfinite(p)]=np.nan
    return out

def emit(meta,a,b,out):
    arms=[a] if b is None else [a,b]
    ok=all(v["beta"] is not None for v in arms)
    beta=(a["beta"] if b is None else b["beta"]-a["beta"]) if ok else np.full(DIM,np.nan)
    sr=dict(**meta,status=a["status"] if b is None else ("descriptive" if ok else "arm_unavailable"))
    for prefix,arm in zip(("reference","target") if b is not None else ("arm",),arms):
        sr.update({prefix+"_"+k:v for k,v in arm["info"].items()})
        for name,c in arm["clusters"].items():
            sr[prefix+"_"+name+"_clusters"]=c["n"];sr[prefix+"_"+name+"_ess"]=c["eff"]
    out["support"].append(sr)
    for method in METHODS:
        v,df,status=method_variance(method,arms)
        if v is None:v=np.full(DIM,np.nan)
        valid=np.isfinite(v)&(v>0)&np.isfinite(beta)
        se=np.full(DIM,np.nan);se[valid]=np.sqrt(v[valid])
        p=np.full(DIM,np.nan);lo=p.copy();hi=p.copy()
        if df is not None:
            p[valid]=2*student.sf(np.abs(beta[valid]/se[valid]),df)
            crit=student.ppf(.975,df)
            lo[valid]=beta[valid]-crit*se[valid];hi[valid]=beta[valid]+crit*se[valid]
        adj=np.full(DIM,np.nan)
        for family in (MEAN,~MEAN):adj[family]=holm(p[family])
        for j,(axis,trait,level) in enumerate(TERMS):
            why=status if status!="available" else ("available" if valid[j] else "negative_zero_or_nonfinite_variance")
            out["effects"].append(dict(**meta,method=method,axis=axis,trait=trait,level=level,
                estimate=float(beta[j]),variance=float(v[j]),se=float(se[j]),
                df=df,lower=float(lo[j]),upper=float(hi[j]),p=float(p[j]),holm=float(adj[j]),status=why))

def panels(sp,dist,state,prefix,x,y,u,lab,good,blocks,nu,out):
    full=np.ones(len(x),dtype=bool);supported=np.isin(lab,list(good))
    specs=[("full",full,False),("supported",supported,False),("equal_supported",supported,True),
        ("full_minus_largest",lab!=0,False)]
    if dist==500:specs += [(f"omit_{prefix}{g+1:03d}",lab!=g,False) for g in sorted(good)]
    saved={}
    for mode in ("record","observer"):
        for scenario,mask,equal in specs:
            meta=dict(species=sp,distance_km=dist,range_state=state,weight=mode,scenario=scenario,case_type="within")
            a=fit(x,y,u,lab,good,mask,mode,equal,blocks,nu)
            emit(meta,a,None,out)
            if scenario in FIXED:saved[mode,scenario]=a
        for g in sorted(good):
            meta=dict(species=sp,distance_km=dist,range_state=state,weight=mode,scenario=prefix+f"{g+1:03d}",case_type="component")
            a=fit(x,y,u,lab,good,lab==g,mode,False,blocks,nu);emit(meta,a,None,out)
    return saved

def verify_inventory(out,bench):
    for name in ("coverage","components","partial"):
        a=pd.DataFrame(out[name]);b=bench[name]
        pd.testing.assert_frame_equal(a,b,check_dtype=False,atol=TOL,rtol=TOL)
    s=pd.DataFrame(out["support"])
    assert len(s)==122+76+48 and not s.duplicated(CASE).any()
    a=s[s.case_type=="within"].merge(bench["support"],on=CASEKEY,validate="one_to_one",suffixes=("","_old"))
    assert len(a)==122
    np.testing.assert_array_equal(a.status,a.status_old)
    for col in ("records","observers","components","supported_components"):
        np.testing.assert_array_equal(a["arm_"+col],a[col])
    for col in ("record_ess","observer_ess"):
        np.testing.assert_allclose(a["arm_"+col],a[col],atol=TOL,rtol=TOL,equal_nan=True)
    e=pd.DataFrame(out["effects"]);key=CASE+["method","axis","trait","level"]
    assert len(e)==len(s)*len(METHODS)*DIM and not e.duplicated(key).any()
    k=CASEKEY+["axis","trait","level"]
    q=e.query('case_type=="within" and method=="observer"').merge(bench["slopes"],on=k,validate="one_to_one")
    assert len(q)==6840
    np.testing.assert_allclose(q.estimate,q.within_component,atol=TOL,rtol=TOL,equal_nan=True)
    old=bench["partial"].rename(columns={"component":"scenario"}).melt(
        id_vars=["species","distance_km","scenario","weight","trait","level"],value_vars=list(AXES),var_name="axis",value_name="old")
    q=e.query('case_type=="component" and method=="observer"').merge(old,on=["species","distance_km","scenario","weight","axis","trait","level"],validate="one_to_one")
    assert len(q)==4560
    np.testing.assert_allclose(q.estimate,q.old,atol=TOL,rtol=TOL,equal_nan=True)
    # Independent one-way coefficient and direct difference replay.
    q=e.query('case_type=="range_difference" and method=="observer"')
    u=e.query('case_type=="within" and method=="observer"').pivot(index=[x for x in k if x!="range_state"],columns="range_state",values="estimate").reset_index()
    q=q.merge(u,on=[x for x in k if x!="range_state"],validate="one_to_one")
    assert len(q)==48*DIM
    np.testing.assert_allclose(q.estimate,q.introduced-q.native,atol=TOL,rtol=TOL,equal_nan=True)
    valid=e.status=="available"
    assert np.isfinite(e.loc[valid,["se","lower","upper","p","holm"]]).all().all()
    assert (e.loc[valid,"holm"]>=e.loc[valid,"p"]-1e-14).all()
    assert e.loc[~valid,"p"].isna().all()

def self_test():
    rng=np.random.default_rng(20261212)
    n=360;lab=np.repeat([0,1,2],120);x=rng.normal(size=(n,5));u=np.arange(n)%180
    b=rng.normal(size=(5,12));y=x@b+lab[:,None]*2
    y+=rng.normal(size=y.shape)*.1
    g={10:np.arange(n)%30,20:np.arange(n)%15}
    a=fit(x,y,u,lab,{0,1,2},np.ones(n,bool),"record",False,g,180)
    assert a["beta"] is not None and np.max(abs(a["beta"]-b.ravel()))<.03
    v,df,status=method_variance("observer",[a,a])
    assert status=="available" and np.max(abs(v))<1e-20
    v,df,status=method_variance("two_way10",[a])
    assert status=="available" and df==29
    np.testing.assert_allclose(holm(np.array([.01,.03,np.nan,.2])),[.04,.09,np.nan,.4],equal_nan=True)
    failed=fit(x,y,u,lab,{0,1,2},np.arange(n)<5,"record",False,g,180)
    assert failed["beta"] is None
    print("PASS clustered scores, shared-arm contrast, fixed support and Holm families",flush=True)

def main():
    self_test()
    from analysis.v5 import part2_global_bio4_direction as G
    from analysis.v5 import part2_unconditioned_niche_phenotype as U
    A,N,T,F,R,S=G.A,G.N,G.T,G.F,G.R,G.S
    assert tuple(G.J.AXES)==AXES and tuple(G.TRAITS)==TRAITS
    for p,sha in ((PR273,SHA273),(PR218,SHA218)):
        assert hashlib.sha256(p.read_bytes()).hexdigest()==sha
        with ZipFile(p) as z:assert z.testzip() is None
    with ZipFile(PR273) as z:
        assert json.load(z.open("receipt.json"))["source"]==161089
        old=pd.read_csv(z.open("partial.csv"))
        tm=pd.read_csv(z.open("trait_mixture.csv"))
    with ZipFile(PR218) as z:
        assert json.load(z.open("receipt.json"))["cohort"]==161089
        oldov=pd.read_csv(z.open("comparison.csv"))
    f='comparison=="introduced_vs_native" and background=="buffer200km" and adjustment=="raw" and scenario=="full"'
    old=old.query(f).set_index(["species","weight","arm","trait","level"])
    tm=tm.query(f).set_index(["species","weight","trait","level"])
    oldov=oldov.query('comparison=="introduced_vs_native" and scale=="all" and weight in ["record","observer"] and space in ["annual3","trait3"]').set_index(["species","weight","space"])
    assert len(old)==96 and old.index.is_unique and len(tm)==48 and tm.index.is_unique and len(oldov)==8 and oldov.index.is_unique
    bench=load_benchmark()
    OUT.mkdir(parents=True,exist_ok=False);T.OUT=OUT
    auth=A.authority_source((ROOT/"private/authority350.zip").read_bytes())
    wild=pd.read_csv(ROOT/"private/focal_wild.csv.gz",dtype={"obs_id":str,"user_id":str},low_memory=False)
    assert len(wild)==297622 and wild.obs_id.is_unique and wild.user_id.notna().all()
    wild["_cell"]=A.angular_cells(wild.latitude,wild.longitude)
    ref_ids=wild.sort_values("obs_id").drop_duplicates(["taxon_name","range_state","_cell","user_id"]).obs_id
    assert len(ref_ids)==144178
    land=A.background_mesh(auth)
    wild,land,_=A.apply_original_five_CHELSA(wild,land,source_meta=Path("analysis/v4/environment_source_metadata.json"),work=ROOT/"private/rasters")
    measured=A.load_three_axis(ROOT/"private/original-measured.csv.gz")
    wild=wild.drop(columns=[k for k in measured if k!="obs_id"],errors="ignore").merge(measured,on="obs_id",how="left",validate="one_to_one")
    out={k:[] for k in ("coverage","components","partial","replay","support","effects")}
    total=0
    for sp,g in wild.groupby("taxon_name",sort=True):
        env,_=N._background_species_audit(auth,land.dropna(subset=list(N.VARIABLES)),sp,land)
        sn,si,_,x0,x1=T.cohort(sp,g.sort_values("obs_id",kind="stable"),env,ref_ids)
        n,m=len(sn),len(si)
        assert (n,m)=={"Cirsium arvense":(45875,40577),"Cirsium vulgare":(30560,44077)}[sp]
        total+=n+m
        frame=pd.concat((sn,si),ignore_index=True)
        y0,y1=F.zscale(sn[R.cols()].to_numpy(float),si[R.cols()].to_numpy(float))
        y=np.vstack((y0,y1));x=np.vstack((x0,x1))
        cut=np.quantile(y0,[.2,.8],axis=0)
        Y=endpoints(y,cut)
        a,b,_=U.pca3(x0,x1)
        spaces=dict(annual3=np.vstack((a,b)),trait3=y)
        names,u=np.unique(frame.user_id.astype(str).to_numpy(),return_inverse=True)
        fold=np.array([S.M.fold(v) for v in names])[u]
        ni,ii=np.arange(n),np.arange(n,n+m)
        lat=frame.latitude.to_numpy(float);lon=frame.longitude.to_numpy(float)
        blocks={d:np.minimum(np.floor((lat+90)/d).astype(int),180//d-1)*(360//d)+np.floor(((lon+180)%360)/d).astype(int) for d in (10,20)}
        for mode in ("record","observer"):
            for arm,ix in (("reference",ni),("target",ii)):
                w=wgt(u[ix],mode);q,_,_=coefficients(x[ix],Y[ix],w)
                assert q is not None
                mean=w@Y[ix]
                for j,(tr,lev) in enumerate((t,l) for t in TRAITS for l in LEVELS):
                    oldq=old.loc[sp,mode,arm,tr,lev][["intercept"]+list(AXES)].to_numpy(float)
                    oldmean=tm.loc[sp,mode,tr,lev]["NN" if arm=="reference" else "II"]
                    err=max(float(np.max(abs(q[:,j]-oldq))),abs(float(mean[j]-oldmean)))
                    assert err<TOL
                    out["replay"].append(dict(species=sp,weight=mode,check=arm+"_"+tr+"_"+lev,max_error=err))
            for space,z in spaces.items():
                v=U.geometry(U.hdr(z[ni],wgt(u[ni],mode)),U.hdr(z[ii],wgt(u[ii],mode)))
                err=abs(v["overlap"]-oldov.loc[sp,mode,space].overlap)
                assert err<TOL,(sp,mode,space,err)
                out["replay"].append(dict(species=sp,weight=mode,check=space+"_overlap",max_error=err))
        for dist in DISTANCES:
            ng=summarize_partition(sp,dist,"native",ni,frame,u,out)
            ig=summarize_partition(sp,dist,"introduced",ii,frame,u,out)
            profiles(sp,dist,{**ng,**ig},x,Y,u,out)
            saved={}
            for state,ix,groups in (("native",ni,ng),("introduced",ii,ig)):
                lab,_=occupied_components(frame.latitude.to_numpy(float)[ix],frame.longitude.to_numpy(float)[ix],dist)
                prefix="N" if state=="native" else "I"
                good={int(k[1:])-1 for k in groups}
                for gid,g in groups.items():
                    np.testing.assert_array_equal(ix[lab==int(gid[1:])-1],g)
                saved[state]=panels(sp,dist,state,prefix,x[ix],Y[ix],u[ix],lab,good,{d:v[ix] for d,v in blocks.items()},len(names),out)
            for mode in ("record","observer"):
                for scenario in ("full","supported","equal_supported","full_minus_largest"):
                    meta=dict(species=sp,distance_km=dist,range_state="introduced_minus_native",weight=mode,scenario=scenario,case_type="range_difference")
                    emit(meta,saved["native"][mode,scenario],saved["introduced"][mode,scenario],out)
        print(sp,"geographic component and comparison summaries complete",flush=True)
    assert total==161089 and len(out["coverage"])==12 and len(out["replay"])==104
    verify_inventory(out,bench)
    sizes={}
    for k,v in out.items():
        d=pd.DataFrame(v)
        assert not set(d)&{"obs_id","user_id","latitude","longitude","siteid","cell_id","pixel_id"}
        d.to_csv(OUT/(k+".csv"),index=False);sizes[k]=len(d)
    (OUT/"receipt.json").write_text(json.dumps(dict(status="COMPLETE",source=total,aggregate_only=True,
        rows=sizes,geographic_cell_degrees=.5,link_distances_km=list(DISTANCES),
        max_replay_error=max(r["max_error"] for r in out["replay"]),source_free_tests="PASS",
        PR273_SHA256=SHA273,PR218_SHA256=SHA218,PR275_SHA256=SHA275,PR277_SHA256=SHA277,observed_geographic_components=True,
        uncertainty_methods=list(METHODS),primary_block_degrees=10,sensitivity_block_degrees=20,
        primary_distance_km=500,minimum_records=100,minimum_observers=20,maximum_condition=1e6,
        not_independent_introduction_events=True),indent=2,allow_nan=False)+"\n")
    print(json.dumps(sizes),flush=True)



if __name__=="__main__":
    if "--self-test" in sys.argv:self_test()
    else:main()
