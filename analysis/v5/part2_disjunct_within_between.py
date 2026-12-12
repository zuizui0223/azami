"""Exact within/between decomposition of fixed five-axis associations. Aggregate only."""
import hashlib,json,sys
from pathlib import Path
from zipfile import ZipFile
import numpy as np
import pandas as pd
from analysis.v5.part2_disjunct_components import (
    AXES,TRAITS,LEVELS,TOL,ROOT,DISTANCES,PR273,SHA273,PR218,SHA218,
    endpoints,coefficients,wgt,summarize_partition,occupied_components,profiles
)
OUT=ROOT/"part2_disjunct_within_between"
PR275=ROOT/"private/pr275_reference.zip"
SHA275="3171e4ab5f477b0c6c309202c0da1122873432323dfb9950a15acd45b75534d3"
EPT=tuple((t,l) for t in TRAITS for l in LEVELS)
CASEKEY=["species","distance_km","range_state","weight","scenario"]
def load_benchmark():
    assert hashlib.sha256(PR275.read_bytes()).hexdigest()==SHA275
    with ZipFile(PR275) as z:
        assert z.testzip() is None
        assert json.load(z.open("receipt.json"))["source"]==161089
        return {k:pd.read_csv(z.open(k+".csv")) for k in ("coverage","components","partial")}

def group_sum(z,w,k,n):
    z=np.asarray(z)
    if z.ndim==1:
        return np.bincount(k,weights=w*z,minlength=n)
    return np.column_stack([np.bincount(k,weights=w*z[:,j],minlength=n) for j in range(z.shape[1])])

def group_center(z,w,k,m):
    return z-(group_sum(z,w,k,len(m))/m[:,None])[k]

def fit_centered(x,y,w):
    root=np.sqrt(w)
    beta,_,rank,s=np.linalg.lstsq(x*root[:,None],y*root[:,None],rcond=None)
    cond=float(s[0]/s[-1]) if s[-1]>0 else np.inf
    return (beta if rank==x.shape[1] and cond<1e6 else None),int(rank),cond

def residualize(x,y,w,axis):
    other=np.arange(x.shape[1])!=axis
    z=np.column_stack((x[:,axis],y))
    b,_,rank,_=np.linalg.lstsq(x[:,other]*np.sqrt(w)[:,None],z*np.sqrt(w)[:,None],rcond=None)
    assert rank==x.shape[1]-1
    r=z-x[:,other]@b
    return r[:,0],r[:,1:]

def pieces(r,z,w,k,m):
    n=len(m)
    gr=group_sum(r,w,k,n)/m
    gz=group_sum(z,w,k,n)/m[:,None]
    r0=r-w@r; z0=z-w@z
    vr=np.sum(w*r0*r0)
    total=np.sum((w*r0)[:,None]*z0,axis=0)
    rw=r-gr[k];zw=z-gz[k]
    within_d=group_sum(rw**2,w,k,n)
    within_n=group_sum(rw[:,None]*zw,w,k,n)
    rb=gr-w@r;zb=gz-w@z
    between_d=m*rb**2
    between_n=(m*rb)[:,None]*zb
    np.testing.assert_allclose(within_d.sum()+between_d.sum(),vr,atol=TOL,rtol=TOL)
    np.testing.assert_allclose((within_n+between_n).sum(0),total,atol=TOL,rtol=TOL)
    return within_d,between_d,within_n,between_n,vr,total

def ess(w):
    return float(w.sum()**2/(w@w)) if w.sum()>0 else 0.

def evaluate(meta,prefix,x,y,u,lab,good,mask,mode,equal,out,include_components=False):
    original_n=len(x);retained=int(mask.sum())
    status=dict(**meta,records=retained,retained_record_fraction=retained/original_n,
        observers=len(np.unique(u[mask])),components=len(np.unique(lab[mask])),
        supported_components=len(set(lab[mask])&good))
    if retained<100 or status["observers"]<20:
        out["support"].append(dict(**status,status="insufficient_records_or_observers"))
        return
    x,y,u,lab=x[mask],y[mask],u[mask],lab[mask]
    ids,k=np.unique(lab,return_inverse=True)
    if equal:
        w=np.zeros(len(u))
        for g in range(len(ids)):
            q=k==g
            w[q]=wgt(u[q],mode)/len(ids)
    else:
        w=wgt(u,mode)
    m=np.bincount(k,weights=w,minlength=len(ids))
    assert np.all(m>0)
    np.testing.assert_allclose(w.sum(),1,atol=TOL)
    if equal:np.testing.assert_allclose(m,1/len(ids),atol=TOL)
    _,uid=np.unique(u,return_inverse=True)
    status.update(record_ess=ess(w),observer_ess=ess(np.bincount(uid,weights=w)),
        component_ess=ess(m),largest_component_mass=float(m.max()),
        sparse_mass=float(m[~np.isin(ids,list(good))].sum()))
    X=x-w@x;Y=y-w@y
    Xw=group_center(x,w,k,m);Yw=group_center(y,w,k,m)
    np.testing.assert_allclose(group_sum(Xw,w,k,len(m)),0,atol=TOL)
    np.testing.assert_allclose(group_sum(Yw,w,k,len(m)),0,atol=TOL)
    b,rank,cond=coefficients(x,y,w)
    bw,rw,cw=fit_centered(Xw,Yw,w)
    status.update(pooled_rank=rank,pooled_condition=cond,within_rank=rw,within_condition=cw,
        status="descriptive" if b is not None and bw is not None else "rank_or_condition_failure",
        pooled_available=b is not None,within_available=bw is not None)
    out["support"].append(status)
    for j,axis in enumerate(AXES):
        for h,(tr,lev) in enumerate(EPT):
            p=float(b[j+1,h]) if b is not None else np.nan
            f=float(bw[j,h]) if bw is not None else np.nan
            out["slopes"].append(dict(**meta,axis=axis,trait=tr,level=lev,
                pooled=p,within_component=f,within_minus_pooled=f-p))
        if b is None:continue
        r,z=residualize(X,Y,w,j)
        wd,bd,wn,bn,den,num=pieces(r,z,w,k,m)
        assert den>0
        np.testing.assert_allclose(num/den,b[j+1],atol=TOL,rtol=TOL)
        if bw is not None:
            rr,zz=residualize(Xw,Yw,w,j)
            fd=group_sum(rr**2,w,k,len(m))
            fn=group_sum(rr[:,None]*zz,w,k,len(m))
            assert fd.sum()>0
            np.testing.assert_allclose(fn.sum(0)/fd.sum(),bw[j],atol=TOL,rtol=TOL)
        else:
            fd=np.full(len(m),np.nan);fn=np.full((len(m),y.shape[1]),np.nan)
        for h,(tr,lev) in enumerate(EPT):
            out["decomposition"].append(dict(**meta,axis=axis,trait=tr,level=lev,
                pooled_information=float(den),within_residual_information=float(wd.sum()),
                between_residual_information=float(bd.sum()),within_information_fraction=float(wd.sum()/den),
                pooled_numerator=float(num[h]),within_residual_numerator=float(wn[:,h].sum()),
                between_residual_numerator=float(bn[:,h].sum()),
                within_contribution_to_pooled=float(wn[:,h].sum()/den),
                between_contribution_to_pooled=float(bn[:,h].sum()/den),
                within_FE_information=float(fd.sum()),within_FE_numerator=float(fn[:,h].sum())))
            if include_components:
                labels=[(prefix+f"{int(v)+1:03d}",ids==v) for v in ids if v in good]
                sparse=~np.isin(ids,list(good))
                if sparse.any():labels.append(("SPARSE_COMBINED",sparse))
                for label,sel in labels:
                    out["component_contribution"].append(dict(**meta,component=label,axis=axis,trait=tr,level=lev,
                        component_mass=float(m[sel].sum()),within_residual_information=float(wd[sel].sum()),
                        between_residual_information=float(bd[sel].sum()),
                        within_contribution_to_pooled=float(wn[sel,h].sum()/den),
                        between_contribution_to_pooled=float(bn[sel,h].sum()/den),
                        within_FE_information=float(fd[sel].sum()),
                        within_FE_numerator=float(fn[sel,h].sum()),
                        contribution_to_within_FE=float(fn[sel,h].sum()/fd.sum()) if bw is not None else np.nan))

def cases(sp,dist,state,prefix,x,Y,u,lab,good,out):
    n=len(x);full=np.ones(n,dtype=bool);supported=np.isin(lab,list(good))
    specs=[("full",full,False),("supported",supported,False),("equal_supported",supported,True),
        ("full_minus_largest",lab!=0,False)]
    if dist==500:
        specs += [(f"omit_{prefix}{g+1:03d}",lab!=g,False) for g in sorted(good)]
    for mode in ("record","observer"):
        for scenario,mask,equal in specs:
            meta=dict(species=sp,distance_km=dist,range_state=state,weight=mode,scenario=scenario)
            evaluate(meta,prefix,x,Y,u,lab,good,mask,mode,equal,out,
                     include_components=dist==500 and scenario=="full")

def verify_inventory(out,bench):
    for name,keys,cols in (
        ("components",["species","distance_km","range_state","component"],["records","observers","occupied_cells"]),
        ("coverage",["species","distance_km","range_state"],["records","all_components","supported_components","supported_records","sparse_components","sparse_records"])):
        a=pd.DataFrame(out[name]).set_index(keys)[cols].sort_index()
        b=bench[name].set_index(keys)[cols].sort_index()
        pd.testing.assert_frame_equal(a,b,check_dtype=False)
    keys=["species","distance_km","component","weight","trait","level"]
    a=pd.DataFrame(out["partial"]).set_index(keys).sort_index()
    b=bench["partial"].set_index(keys).sort_index()
    assert a.index.equals(b.index) and len(a)==912
    np.testing.assert_array_equal(a.status,b.status)
    np.testing.assert_allclose(a[["intercept"]+list(AXES)],b[["intercept"]+list(AXES)],atol=TOL,rtol=TOL,equal_nan=True)
    s=pd.DataFrame(out["support"]);assert not s.duplicated(CASEKEY).any()
    d=pd.DataFrame(out["slopes"]);assert not d.duplicated(CASEKEY+["axis","trait","level"]).any()
    v=pd.DataFrame(out["decomposition"]);assert not v.duplicated(CASEKEY+["axis","trait","level"]).any()
    z=v.merge(d,on=CASEKEY+["axis","trait","level"],validate="one_to_one")
    np.testing.assert_allclose(z.within_contribution_to_pooled+z.between_contribution_to_pooled,z.pooled,atol=TOL,rtol=TOL)
    np.testing.assert_allclose(z.within_FE_numerator/z.within_FE_information,z.within_component,atol=TOL,rtol=TOL,equal_nan=True)
    c=pd.DataFrame(out["component_contribution"])
    c=c.groupby(CASEKEY+["axis","trait","level"],as_index=False)[["within_contribution_to_pooled","between_contribution_to_pooled","contribution_to_within_FE"]].sum(min_count=1)
    zz=c.merge(d,on=CASEKEY+["axis","trait","level"],validate="one_to_one")
    np.testing.assert_allclose(zz.within_contribution_to_pooled+zz.between_contribution_to_pooled,zz.pooled,atol=TOL,rtol=TOL)
    np.testing.assert_allclose(zz.contribution_to_within_FE,zz.within_component,atol=TOL,rtol=TOL,equal_nan=True)

def self_test():
    rng=np.random.default_rng(20261212)
    lab=np.repeat(np.arange(3),[120,240,360]);n=len(lab)
    x=rng.normal(size=(n,5));x[:,0]+=2*lab
    u=np.arange(n);w=np.ones(n)/n
    _,k=np.unique(lab,return_inverse=True);m=np.bincount(k,weights=w)
    y=(2*lab).astype(float)[:,None]
    X=x-w@x;Y=y-w@y;Xw=group_center(x,w,k,m);Yw=group_center(y,w,k,m)
    b,_,_=fit_centered(X,Y,w);f,_,_=fit_centered(Xw,Yw,w)
    assert b[0,0]>.5 and np.max(np.abs(f))<TOL
    r,z=residualize(X,Y,w,0);wd,bd,wn,bn,den,num=pieces(r,z,w,k,m)
    np.testing.assert_allclose((wn+bn).sum(0)/den,b[0],atol=TOL)
    y=x@np.array([[3.],[-1.],[.5],[0.],[2.]])+2
    Xw=group_center(x,w,k,m);Yw=group_center(y,w,k,m)
    f,_,_=fit_centered(Xw,Yw,w);np.testing.assert_allclose(f[:,0],[3.,-1.,.5,0.,2.],atol=TOL)
    assert fit_centered(np.zeros_like(x),y,w)[0] is None
    ww=np.zeros(n)
    for g in range(3):ww[k==g]=wgt(u[k==g],"observer")/3
    np.testing.assert_allclose(np.bincount(k,weights=ww),1/3,atol=TOL)
    print("PASS FWL covariance/information identity, between-only and within signal, rank and component balance",flush=True)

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
    out={k:[] for k in ("coverage","components","partial","replay","support","slopes","decomposition","component_contribution")}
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
            for state,ix,groups in (("native",ni,ng),("introduced",ii,ig)):
                lab,_=occupied_components(frame.latitude.to_numpy(float)[ix],frame.longitude.to_numpy(float)[ix],dist)
                prefix="N" if state=="native" else "I"
                good={int(k[1:])-1 for k in groups}
                for gid,g in groups.items():
                    np.testing.assert_array_equal(ix[lab==int(gid[1:])-1],g)
                cases(sp,dist,state,prefix,x[ix],Y[ix],u[ix],lab,good,out)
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
        PR273_SHA256=SHA273,PR218_SHA256=SHA218,PR275_SHA256=SHA275,observed_geographic_components=True,
        primary_distance_km=500,minimum_records=100,minimum_observers=20,maximum_condition=1e6,
        not_independent_introduction_events=True),indent=2,allow_nan=False)+"\n")
    print(json.dumps(sizes),flush=True)


if __name__=="__main__":
    if "--self-test" in sys.argv:self_test()
    else:main()
