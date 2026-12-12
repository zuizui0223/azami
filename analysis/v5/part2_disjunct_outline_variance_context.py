"""Continuous variance partition of original occupied exterior bands and hard-cell sensitivity."""
import json,sys
from pathlib import Path
import numpy as np
import pandas as pd
from analysis.v5.part2_disjunct_available_climate_head_space import (
 ROOT,TRAITS,AXES,TOL,DISTANCES,BANDS,STEP,H,CASE,KEY,SUBS,MODULES,STATE,LEVELS,
 checked,core,membership,wgt,summary,band,summarize_partition,replay,partition,geo,BACKGROUNDS,
 self_test as previous_test
)
OUT=ROOT/"part2_disjunct_outline_variance_context"
SHA283="4a201eaf4127c0683f49a433977bcb29ea445d621c5c0dd9c29cf875d283d9f5"
ARMS=("core","exterior","exterior_represented","exterior_weak")
PAIRS=(("exterior_vs_core","core","exterior"),("represented_vs_core","core","exterior_represented"),
       ("weak_vs_core","core","exterior_weak"),("weak_vs_represented","exterior_represented","exterior_weak"))
REPLAY_PAIRS=PAIRS+(("exterior_vs_native","native_all","exterior"),
 ("represented_vs_native","native_all","exterior_represented"),("weak_vs_native","native_all","exterior_weak"))

def grid_lookup(pc,lo,mask):
    i=np.floor(pc/STEP+.5).astype(np.int64)-lo
    valid=np.all((i>=0)&(i<np.asarray(mask.shape)),axis=1)
    a=np.zeros(len(pc),bool);a[valid]=mask[tuple(i[valid].T)]
    return a

def contexts(frame,cat,month):
    a={"joint_states":np.ravel_multi_index(cat.T,(3,3,3))}
    for k,tr in enumerate(TRAITS):
        ix=[i for i in range(3) if i!=k]
        a["other_"+tr]=np.ravel_multi_index(cat[:,ix].T,(3,3))
    lat,lon=geo(frame).T
    for d in (1,5):
        g=np.minimum(np.floor((lat+90)/d).astype(int),180//d-1)*(360//d)+np.floor(((lon+180)%360)/d).astype(int)
        a["cell"+str(d)]=g
        if d==1:a["cell1_month"]=g*13+month
    return a

def ess(w):
    return float(w.sum()**2/(w@w)) if w@w>0 else 0.

def observer_ess(w,u):
    return ess(np.bincount(np.unique(u,return_inverse=True)[1],weights=w))

def cov(y,w):
    mu=w@y;z=y-mu
    return z.T@(w[:,None]*z)

def stats(y,w,u,k,n):
    mass=np.bincount(k,weights=w,minlength=n)
    mu=np.column_stack([np.bincount(k,weights=w*y[:,j],minlength=n) for j in range(3)])
    mu=np.divide(mu,mass[:,None],out=np.zeros_like(mu),where=mass[:,None]>0)
    z=y-mu[k];C=np.zeros((n,3,3))
    for a in range(3):
        for b in range(a,3):
            v=np.bincount(k,weights=w*z[:,a]*z[:,b],minlength=n)
            C[:,a,b]=C[:,b,a]=np.divide(v,mass,out=np.zeros_like(v),where=mass>0)
    rs=np.bincount(k,weights=w*w,minlength=n)
    pairs,inv=np.unique(np.column_stack((k,u)),axis=0,return_inverse=True)
    obs=np.bincount(inv,weights=w)
    os=np.bincount(pairs[:,0],weights=obs*obs,minlength=n)
    re=np.divide(mass**2,rs,out=np.zeros(n),where=rs>0)
    oe=np.divide(mass**2,os,out=np.zeros(n),where=os>0)
    return mass,mu,C,re,oe

def mix(m,mu,C):
    cen=m@mu;z=mu-cen
    within=np.einsum("i,ijk->jk",m,C)
    between=z.T@(m[:,None]*z)
    return within,between,within+between

def decompose(y,u,g,w0,w1):
    _,k=np.unique(g,return_inverse=True);n=int(k.max()+1)
    p,mu0,C0,r0,o0=stats(y,w0,u,k,n)
    q,mu1,C1,r1,o1=stats(y,w1,u,k,n)
    a,b=mix(p,mu0,C0),mix(q,mu1,C1)
    np.testing.assert_allclose(a[2],cov(y,w0),atol=TOL,rtol=TOL)
    np.testing.assert_allclose(b[2],cov(y,w1),atol=TOL,rtol=TOL)
    valid=(p>0)&(q>0)&(r0>=5-TOL)&(r1>=5-TOL)&(o0>=5-TOL)&(o1>=5-TOL)
    m=np.minimum(p,q)*valid;mass=float(m.sum());info=dict(groups=n,eligible_groups=int(valid.sum()),common_mass=mass)
    if mass<=0:
        return a,b,None,None,info|dict(matched_status="no_shared_context")
    m/=mass
    w0m=w0*np.divide(m,p,out=np.zeros(n),where=p>0)[k]
    w1m=w1*np.divide(m,q,out=np.zeros(n),where=q>0)[k]
    np.testing.assert_allclose([w0m.sum(),w1m.sum()],[1,1],atol=TOL)
    re0,re1,oe0,oe1=ess(w0m),ess(w1m),observer_ess(w0m,u),observer_ess(w1m,u)
    info.update(reference_record_ess=re0,target_record_ess=re1,reference_observer_ess=oe0,target_observer_ess=oe1)
    ok=mass>=.10-TOL and min(re0,re1,oe0,oe1)>=20-TOL
    info["matched_status"]="descriptive" if ok else "insufficient_common_context"
    if not ok:return a,b,None,None,info
    c,d=mix(m,mu0,C0),mix(m,mu1,C1)
    np.testing.assert_allclose(c[2],cov(y,w0m),atol=TOL,rtol=TOL)
    np.testing.assert_allclose(d[2],cov(y,w1m),atol=TOL,rtol=TOL)
    return a,b,c,d,info

def emit_context(meta,y,u,g,w0,w1,subsets,out):
    a,b,c,d,info=decompose(y,u,g,w0,w1)
    for mode,v,t in (("raw",a,b),("common_context",c,d)):
        ok=v is not None and t is not None
        status="descriptive" if ok else info["matched_status"]
        for ix in subsets:
            name="+".join(TRAITS[j] for j in ix)
            row=dict(**meta,standardization=mode,module=name,status=status,**info)
            for j,k in enumerate(("within","between","total")):
                x=float(np.trace(v[j][np.ix_(ix,ix)])) if ok else np.nan
                z=float(np.trace(t[j][np.ix_(ix,ix)])) if ok else np.nan
                row.update({k+"_reference":x,k+"_target":z,k+"_delta":z-x})
            out["variance"].append(row)
            if ok:np.testing.assert_allclose(row["within_delta"]+row["between_delta"],row["total_delta"],atol=TOL)
        # export six unique covariance terms, or single diagonal for other-module context
        use=tuple(range(3)) if len(subsets)>1 else subsets[0]
        for i in use:
            for j in use:
                if j<i:continue
                row=dict(**meta,standardization=mode,trait1=TRAITS[i],trait2=TRAITS[j],status=status)
                for k,name in enumerate(("within","between","total")):
                    x=float(v[k][i,j]) if ok else np.nan;z=float(t[k][i,j]) if ok else np.nan
                    row.update({name+"_reference":x,name+"_target":z,name+"_delta":z-x})
                out["covariance"].append(row)

def state_freq(cat,w):
    return np.bincount(np.ravel_multi_index(cat.T,(3,3,3)),weights=w,minlength=27)

def output_group(meta,ni,j,y,u,cat,cut,wr,wt,parts,hard,ctx,ps,pm,pt,out):
    key=tuple(meta[k] for k in KEY)
    for assignment,part in (("soft",parts),("hard_grid",hard)):
        weights={"native_all":wr};profiles={"native_all":summary(y[ni],wr,cut)}
        ok={"native_all":True};freq={"native_all":state_freq(cat[ni],wr)}
        for arm in ARMS:
            a,z=band(y[j],wt,u[j],cut,part[arm][j])
            out["support"].append(dict(**meta,assignment=assignment,arm=arm,**a))
            ok[arm]=a["supported"]
            if ok[arm]:
                ww=wt*part[arm][j];ww/=ww.sum();weights[arm]=ww;profiles[arm]=summary(y[j],ww,cut)
                freq[arm]=state_freq(cat[j],ww)
            if assignment=="soft":
                fields=("mass","record_ess","observer_ess","supported")
                err=replay([a[k] for k in fields],[ps.loc[key+(arm,),k] for k in fields])
                if ok[arm]:
                    for st,f in zip(STATE,freq[arm]):
                        state="|".join(LEVELS[i] for i in st)
                        err=max(err,replay(f,pt.loc[key+(arm,state),"frequency"]))
                out["replay"].append(dict(**meta,check=arm,max_error=err))
        if assignment=="soft":
            for contrast,a,b in REPLAY_PAIRS:
                if not (ok[a] and ok[b]):continue
                err=0.
                for ix,mod in zip(SUBS,MODULES):
                    q=pm.loc[key+(contrast,mod)]
                    # Raw trace remains available if a lattice memory gate occurred.
                    err=max(err,replay([profiles[a][list(ix),1].sum(),profiles[b][list(ix),1].sum()],
                                       [q.trace_reference,q.trace_target]))
                out["replay"].append(dict(**meta,check=contrast,max_error=err))
        for contrast,a,b in PAIRS:
            mm=dict(**meta,assignment=assignment,contrast=contrast)
            if not (ok[a] and ok[b]):
                out["weight_overlap"].append(dict(**mm,status="unsupported_band"));continue
            w0,w1=weights[a],weights[b]
            tv=.5*float(np.abs(w1-w0).sum());shared=float(np.minimum(w0,w1).sum())
            np.testing.assert_allclose(tv+shared,1,atol=TOL)
            if assignment=="hard_grid":np.testing.assert_allclose(shared,0.,atol=TOL)
            out["weight_overlap"].append(dict(**mm,status="descriptive",observation_weight_TV=tv,shared_observation_weight=shared))
            for name,g in ctx.items():
                subs=SUBS if not name.startswith("other_") else ((TRAITS.index(name.removeprefix("other_")),),)
                emit_context(dict(**mm,context=name),y[j],u[j],g[j],w0,w1,subs,out)

def self_test():
    previous_test()
    rng=np.random.default_rng(20261212);y=rng.normal(size=(300,3));u=np.arange(300)
    g=np.repeat(np.arange(3),100);w=np.ones(300)/300
    a,b,c,d,info=decompose(y,u,g,w,w)
    assert info["matched_status"]=="descriptive"
    np.testing.assert_allclose(a,b,atol=TOL);np.testing.assert_allclose(c,d,atol=TOL)
    a,b,c,d,info=decompose(y,u,g,w*(g==0)*3,w*(g==2)*3)
    assert c is None and info["common_mass"]==0
    lo=np.array([-1,-1,-1]);mask=np.ones((3,3,3),bool)
    assert np.array_equal(grid_lookup(np.array([[0,0,0],[10,0,0]]),lo,mask),[True,False])
    print("PASS raw and common-context covariance identity, no shared support and hard-cell assignment",flush=True)

def main():
    self_test()
    from analysis.v5 import part2_global_bio4_direction as G
    from analysis.v5 import part2_unconditioned_niche_phenotype as U
    D,A,N,T,F,R=G.D,G.A,G.N,G.T,G.F,G.R
    assert D.FLOOR==1e-4 and U.G.H==H and U.G.STEP==STEP
    with checked("pr283_reference.zip",SHA283) as z:
        assert json.load(z.open("receipt.json"))["source"]==161089
        old={k:pd.read_csv(z.open(k+".csv")) for k in ("components","coverage","background","support","metrics","states","history","distance","climate")}
    ps=old["support"].set_index(KEY+["arm"])
    pm=old["metrics"].set_index(KEY+["contrast","module"])
    pt=old["states"].set_index(KEY+["arm","state"])
    assert ps.index.is_unique and pm.index.is_unique and pt.index.is_unique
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




    out={k:[] for k in ("coverage","components","background","support","replay","failed","weight_overlap","variance","covariance","date_support")}
    total=0
    for sp,g in wild.groupby("taxon_name",sort=True):
        env,_=N._background_species_audit(auth,land.dropna(subset=list(N.VARIABLES)),sp,land)
        sn,si,_,x0,x1=T.cohort(sp,g.sort_values("obs_id",kind="stable"),env,ref_ids)
        n,m=len(sn),len(si);total+=n+m
        assert (n,m)=={"Cirsium arvense":(45875,40577),"Cirsium vulgare":(30560,44077)}[sp]
        frame=pd.concat((sn,si),ignore_index=True)
        y0,y1=F.zscale(sn[R.cols()].to_numpy(float),si[R.cols()].to_numpy(float))
        y=np.vstack((y0,y1));cut=np.quantile(y0,[.2,.8],axis=0)
        pc,env=D.scale_annual(sn,si,env,x0,x1);x=np.vstack((x0,x1))
        _,u=np.unique(frame.user_id.astype(str),return_inverse=True)
        ni,ii=np.arange(n),np.arange(n,n+m)
        dt=pd.to_datetime(frame.observed_on,format="mixed",errors="coerce",utc=True)
        month=dt.dt.month.fillna(0).to_numpy(int)
        out["date_support"].append(dict(species=sp,records=len(frame),valid_month=int((month>0).sum())))
        cat=np.where(y<cut[0],0,np.where(y>cut[1],2,1))
        ctx=contexts(frame,cat,month)
        nw=g[g.range_state.eq("native")];nw=nw[np.isfinite(geo(nw)).all(1)]
        bn=env[env._range.eq("native")]
        bg={}
        for name in BACKGROUNDS:
            b=D.buffer(bn,nw) if name=="buffer200km" else bn
            meta=dict(species=sp,background=name,background_points=len(b),area_weight=float(b._area_weight.sum()))
            if len(b)<D.MIN_BG:
                out["background"].append(dict(**meta,status="insufficient_background_points"));continue
            try:l=D.Lattice(b[["pc0","pc1","pc2"]].to_numpy(float),b._area_weight.to_numpy(float))
            except ValueError as e:
                if "lattice memory gate" not in str(e):raise
                out["background"].append(dict(**meta,status="lattice_memory_gate"));continue
            mask=l.p>=l.p.max()*D.FLOOR
            bg[name]=(l.lo,mask)
            out["background"].append(dict(**meta,status="descriptive",represented_background_mass=float(l.p[mask].sum()),represented_cells=int(mask.sum())))
        for d in DISTANCES:
            summarize_partition(sp,d,"native",ni,frame,u,out)
            ig=summarize_partition(sp,d,"introduced",ii,frame,u,out)
            for mode in ("record","observer"):
                wr=wgt(u[ni],mode)
                for hdr in BANDS:
                    lo,c,expected=core(U,pc[ni],wr,hdr);mem=membership(pc,lo,c)
                    np.testing.assert_allclose(wr@mem[ni],expected,atol=TOL)
                    for name in BACKGROUNDS:
                        if name not in bg:
                            for gid in ig:out["failed"].append(dict(species=sp,comparison="introduced_component",distance_km=d,target_group=gid,weight=mode,hdr=hdr,background=name,status="background_unavailable"))
                            continue
                        blo,b=bg[name];er,ew,cw,br=partition(pc,lo,c,blo,b,mem)
                        parts=dict(core=mem,exterior=1-mem,exterior_represented=er,exterior_weak=ew)
                        hc=grid_lookup(pc,lo,c);hb=grid_lookup(pc,blo,b)
                        hard=dict(core=hc.astype(float),exterior=(~hc).astype(float),exterior_represented=((~hc)&hb).astype(float),exterior_weak=((~hc)&(~hb)).astype(float))
                        for gid,j in ig.items():
                            meta=dict(species=sp,comparison="introduced_component",distance_km=d,target_group=gid,weight=mode,hdr=hdr,background=name)
                            output_group(meta,ni,j,y,u,cat,cut,wr,wgt(u[j],mode),parts,hard,ctx,ps,pm,pt,out)
        print(sp,"background partition completed",flush=True)

    assert total==161089 and not out["failed"]
    for name,keys,cols in (("components",["species","distance_km","range_state","component"],["records","observers","occupied_cells"]),
                           ("coverage",["species","distance_km","range_state"],["records","all_components","supported_components","supported_records","sparse_components","sparse_records"])):
        a=pd.DataFrame(out[name]).set_index(keys)[cols].sort_index();b=old[name].set_index(keys)[cols].sort_index()
        pd.testing.assert_frame_equal(a,b,check_dtype=False)
    out={k:pd.DataFrame(v) for k,v in out.items()}
    out["failed"]=pd.DataFrame(columns=KEY+["status"])
    assert len(out["support"])==208*2*4 and len(out["weight_overlap"])==208*2*4
    s=out["support"];assert not s.duplicated(KEY+["assignment","arm"]).any()
    p=s.pivot(index=KEY+["assignment"],columns="arm",values="mass")
    np.testing.assert_allclose(p.core+p.exterior,1,atol=TOL)
    np.testing.assert_allclose(p.exterior,p.exterior_represented+p.exterior_weak,atol=TOL)
    assert len(out["replay"])>0 and out["replay"].max_error.max()<TOL
    for name in ("history","distance","climate"):out[name]=old[name]
    sizes={}
    for k,d in out.items():
        assert not set(d)&{"latitude","longitude","user_id","obs_id","cell_id","siteid"}
        d.to_csv(OUT/(k+".csv"),index=False);sizes[k]=len(d)
    (OUT/"receipt.json").write_text(json.dumps(dict(status="COMPLETE",source=total,aggregate_only=True,rows=sizes,
        PR283_SHA256=SHA283,max_replay_error=float(out["replay"].max_error.max()),source_free_tests="PASS",
        age_assignment=False,common_context_mass=.10,minimum_context_record_observer_ess=5,
        hard_cell_assignment="nearest_fixed_grid_no_occurrence_smoothing"),indent=2)+"\n")
    print(json.dumps(sizes),flush=True)
if __name__=="__main__":
    if "--self-test" in sys.argv:self_test()
    else:main()
