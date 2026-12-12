"""Own S2: exact four-part geography decomposition, fixed PR289 support."""
import json,sys
from pathlib import Path
import numpy as np
import pandas as pd
from analysis.v5.part2_disjunct_local_frequency_redistribution import (
 ROOT,TRAITS,TOL,DISTANCES,BANDS,STEP,H,CASE,SUBS,MODULES,STATE,LEVELS,
 K,CONTEXTS,STATE_NAMES,checked,core,membership,wgt,band,summarize_partition,
 replay,grid_lookup,contexts,stats,ess,observer_ess,project,frequency,tv,common_context
)
OUT=ROOT/"part2_disjunct_residual_geography"
SHA289="f681a801cb99073e0aa78dbcc465c292f28e2cf64c4c5c975bfe570cf83dce27"
PARTS=("common","eligible_excess","ineligible_shared","one_sided")
FIELDS=("groups","eligible_groups","common_mass","reference_record_ess","target_record_ess","reference_observer_ess","target_observer_ess")

def split(y,u,g,w0,w1,state):
    _,k=np.unique(g,return_inverse=True);n=int(k.max()+1)
    p,_,_,r0,o0=stats(y,w0,u,k,n)
    q,_,_,r1,o1=stats(y,w1,u,k,n)
    shared=(p>0)&(q>0)
    eligible=shared&(r0>=5-TOL)&(r1>=5-TOL)&(o0>=5-TOL)&(o1>=5-TOL)
    poor=shared&~eligible
    one=(p>0)^(q>0)
    s=np.minimum(p,q)*eligible
    m=float(s.sum())
    a=w0*np.divide(s,p,out=np.zeros(n),where=p>0)[k]
    b=w1*np.divide(s,q,out=np.zeros(n),where=q>0)[k]
    parts0=np.stack((a,(w0-a)*eligible[k],w0*poor[k],w0*one[k]))
    parts1=np.stack((b,(w1-b)*eligible[k],w1*poor[k],w1*one[k]))
    for parts,w in ((parts0,w0),(parts1,w1)):
        assert parts.min()>=-TOL
        np.testing.assert_allclose(parts.sum(axis=0),w,atol=TOL)
    F0=np.stack([frequency(state,v) for v in parts0])
    F1=np.stack([frequency(state,v) for v in parts1])
    np.testing.assert_allclose(F0.sum(axis=0),frequency(state,w0),atol=TOL)
    np.testing.assert_allclose(F1.sum(axis=0),frequency(state,w1),atol=TOL)
    np.testing.assert_allclose([F0[0].sum(),F1[0].sum()],m,atol=TOL)
    counts=dict(eligible_groups=int(eligible.sum()),ineligible_shared_groups=int(poor.sum()),one_sided_groups=int(one.sum()),
                reference_only_groups=int(((p>0)&(q==0)).sum()),target_only_groups=int(((q>0)&(p==0)).sum()))
    assert counts["eligible_groups"]+counts["ineligible_shared_groups"]+counts["one_sided_groups"]<=n
    return F0,F1,counts,m

def emit(meta,context,F0,F1,counts,m,out):
    P=F0.sum(0);Q=F1.sum(0);D=Q-P
    a=F0.sum(1);b=F1.sum(1);delta=F1-F0
    center=delta-(b-a)[:,None]*(P+Q)[None,:]/2
    np.testing.assert_allclose(center.sum(1),0,atol=TOL)
    np.testing.assert_allclose(center.sum(0),D,atol=TOL)
    np.testing.assert_allclose(center[0],delta[0],atol=TOL)
    key=dict(**meta,context=context)
    out["counts"].append(dict(**key,**counts,common_mass=m))
    for l,part in enumerate(PARTS):
        out["mass"].append(dict(**key,part=part,reference_mass=float(a[l]),target_mass=float(b[l]),mass_delta=float(b[l]-a[l])))
        for st,t in zip(STATE_NAMES,range(27)):
            out["states"].append(dict(**key,part=part,state=st,reference_mass=float(F0[l,t]),target_mass=float(F1[l,t]),
                  delta=float(delta[l,t]),centered_delta=float(center[l,t])))
    for ix,mod in zip(SUBS,MODULES):
        dd=project(D,ix);T=tv(dd);raw=project(delta,ix);cc=project(center,ix)
        ar=.5*(raw@np.sign(dd));ac=.5*(cc@np.sign(dd))
        np.testing.assert_allclose([ar.sum(),ac.sum()],[T,T],atol=TOL)
        for l,part in enumerate(PARTS):
            out["metrics"].append(dict(**key,module=mod,part=part,raw_TV=T,aligned=float(ar[l]),centered_aligned=float(ac[l]),
                 aligned_share=float(ar[l]/T) if T>1e-15 else np.nan,
                 centered_share=float(ac[l]/T) if T>1e-15 else np.nan))
    return P,Q

def output(meta,j,y,u,state,cut,wt,mem,ctx,ps,pt,pc,pm,out):
    key=tuple(meta[k] for k in K)
    err=0.;weights={}
    for arm,part in (("target_core",mem[j]),("target_exterior",1-mem[j])):
        info,_=band(y[j],wt,u[j],cut,part)
        old=ps.loc[key+(arm,)]
        err=max(err,replay([info[k] for k in ("mass","record_ess","observer_ess","supported")],[old[k] for k in ("mass","record_ess","observer_ess","supported")]))
        if info["supported"]:
            w=wt*part;w/=w.sum();weights[arm]=w
    both=len(weights)==2
    prior=pc.loc[key+("raw",)]
    assert (prior.status=="descriptive")==both
    if both:
        a,b=weights["target_core"],weights["target_exterior"]
        for field,w in (("reference",a),("target",b)):
            err=max(err,replay(frequency(state[j],w),[pt.loc[key+("raw",st),field] for st in STATE_NAMES]))
        for ix,mod in zip(SUBS,MODULES):
            err=max(err,replay(tv(project(frequency(state[j],b)-frequency(state[j],a),ix)),pm.loc[key+("raw",mod),"categorical_TV"]))
    for context in CONTEXTS:
        prior=pc.loc[key+(context,)]
        if not both:
            assert prior.status=="unsupported_band"
            out["support"].append(dict(**meta,context=context,status="unsupported_band"))
            continue
        info,z=common_context(y[j],u[j],ctx[context][j],a,b)
        assert info["status"]==prior.status,(meta,context,info["status"],prior.status)
        err=max(err,replay([info.get(k,np.nan) for k in FIELDS],[prior[k] for k in FIELDS]))
        out["support"].append(dict(**meta,context=context,**info))
        if z is None:continue
        F0,F1,counts,m=split(y[j],u[j],ctx[context][j],a,b,state[j])
        err=max(err,replay(m,prior.common_mass))
        assert counts["eligible_groups"]==prior.eligible_groups
        for field,F in (("reference",F0),("target",F1)):
            err=max(err,replay(F[0]/m,[pt.loc[key+(context,st),field] for st in STATE_NAMES]))
            err=max(err,replay(F.sum(0),[pt.loc[key+("raw",st),field] for st in STATE_NAMES]))
        P,Q=emit(meta,context,F0,F1,counts,m,out)
        for ix,mod in zip(SUBS,MODULES):
            err=max(err,replay(tv(project(Q-P,ix)),pm.loc[key+("raw",mod),"categorical_TV"]))
    out["replay"].append(dict(**meta,max_error=err))

def self_test():
    rng=np.random.default_rng(20261212)
    # Two eligible contexts, one shared but low ESS, two one-sided.
    g=np.repeat(np.arange(5),40);y=rng.normal(size=(200,3));u=np.arange(200)
    state=rng.integers(0,27,len(g))
    w0=np.repeat([.3,.2,.1,.4,0.],40)/40;w1=np.repeat([.1,.4,.1,0.,.4],40)/40
    u[g==2]=999
    F0,F1,n,m=split(y,u,g,w0,w1,state)
    np.testing.assert_allclose(m,.3,atol=TOL)
    assert n==dict(eligible_groups=2,ineligible_shared_groups=1,one_sided_groups=2,reference_only_groups=1,target_only_groups=1)
    np.testing.assert_allclose(F0.sum(1),[.3,.2,.1,.4],atol=TOL)
    np.testing.assert_allclose(F1.sum(1),[.3,.2,.1,.4],atol=TOL)
    out={k:[] for k in ("counts","mass","states","metrics")}
    emit({},"test",F0,F1,n,m,out)
    assert len(out["metrics"])==28 and len(out["states"])==108
    for _ in range(100):
        a=rng.dirichlet(np.ones(108)).reshape(4,27);b=rng.dirichlet(np.ones(108)).reshape(4,27)
        # common component must have same mass
        b[0]*=a[0].sum()/b[0].sum();b[1:]*=(1-b[0].sum())/b[1:].sum()
        out={k:[] for k in ("counts","mass","states","metrics")}
        emit({},"test",a,b,{},a[0].sum(),out)
    print("PASS four nonnegative weight partitions and centered TV closure",flush=True)

def main():
    self_test()
    from analysis.v5 import part2_global_bio4_direction as G
    from analysis.v5 import part2_unconditioned_niche_phenotype as U
    A,N,T,F,R=G.A,G.N,G.T,G.F,G.R
    assert U.G.H==H and U.G.STEP==STEP
    with checked("pr289_reference.zip",SHA289) as z:
        receipt=json.load(z.open("receipt.json"))
        assert receipt["source"]==161089 and receipt["aggregate_only"] and not receipt["external_experimental_inputs"]
        old={k:pd.read_csv(z.open(k+".csv"),float_precision="round_trip") for k in ("components","coverage","support","states","context_support","metrics","original_history","original_distance")}
    ps=old["support"].set_index(K+["arm"])
    pt=old["states"].set_index(K+["context","state"])
    pc=old["context_support"].set_index(K+["context"])
    pm=old["metrics"].set_index(K+["context","module"])
    assert all(q.index.is_unique for q in (ps,pt,pc,pm))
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







    out={k:[] for k in ("coverage","components","support","counts","mass","states","metrics","replay")}
    total=0
    for sp,g in wild.groupby("taxon_name",sort=True):
        env,_=N._background_species_audit(auth,land.dropna(subset=list(N.VARIABLES)),sp,land)
        sn,si,_,x0,x1=T.cohort(sp,g.sort_values("obs_id",kind="stable"),env,ref_ids)
        n,m=len(sn),len(si);total+=n+m
        assert (n,m)=={"Cirsium arvense":(45875,40577),"Cirsium vulgare":(30560,44077)}[sp]
        frame=pd.concat((sn,si),ignore_index=True)
        y0,y1=F.zscale(sn[R.cols()].to_numpy(float),si[R.cols()].to_numpy(float))
        y=np.vstack((y0,y1));cut=np.quantile(y0,[.2,.8],axis=0)
        a,b,_=U.pca3(x0,x1);pc3=np.vstack((a,b))
        _,u=np.unique(frame.user_id.astype(str),return_inverse=True)
        ni,ii=np.arange(n),np.arange(n,n+m)
        month=pd.to_datetime(frame.observed_on,format="mixed",errors="coerce",utc=True).dt.month.fillna(0).to_numpy(int)
        cat=np.where(y<cut[0],0,np.where(y>cut[1],2,1))
        state=np.ravel_multi_index(cat.T,(3,3,3));ctx=contexts(frame,cat,month)
        cached={}
        for mode in ("record","observer"):
            wr=wgt(u[ni],mode)
            for hdr in BANDS:
                lo,c,expected=core(U,pc3[ni],wr,hdr);mem=membership(pc3,lo,c)
                np.testing.assert_allclose(wr@mem[ni],expected,atol=TOL)
                cached[(mode,hdr)]=(mem,grid_lookup(pc3,lo,c).astype(float))
        for d in DISTANCES:
            summarize_partition(sp,d,"native",ni,frame,u,out)
            ig=summarize_partition(sp,d,"introduced",ii,frame,u,out)
            for mode in ("record","observer"):
                for hdr in BANDS:
                    soft,hard=cached[(mode,hdr)]
                    for gid,j in ig.items():
                        wt=wgt(u[j],mode)
                        for assignment,mem in (("soft",soft),("hard_grid",hard)):
                            meta=dict(species=sp,comparison="introduced_component",distance_km=d,target_group=gid,
                                  weight=mode,hdr=hdr,assignment=assignment)
                            output(meta,j,y,u,state,cut,wt,mem,ctx,ps,pt,pc,pm,out)
        print(sp,"four-part geographic redistribution complete",flush=True)
    assert total==161089
    for name,keys,cols in (("components",["species","distance_km","range_state","component"],["records","observers","occupied_cells"]),
                           ("coverage",["species","distance_km","range_state"],["records","all_components","supported_components","supported_records","sparse_components","sparse_records"])):
        a=pd.DataFrame(out[name]).set_index(keys)[cols].sort_index();b=old[name].set_index(keys)[cols].sort_index()
        pd.testing.assert_frame_equal(a,b,check_dtype=False)
    out={k:pd.DataFrame(v) for k,v in out.items()}
    assert len(out["support"])==624 and len(out["replay"])==208
    assert len(out["counts"])==333 and len(out["mass"])==333*4
    assert len(out["states"])==333*4*27 and len(out["metrics"])==333*4*7
    for name in ("original_history","original_distance"):out[name]=old[name]
    assert out["replay"].max_error.max()<TOL
    sizes={}
    for k,d in out.items():
        assert not set(d)&{"latitude","longitude","user_id","obs_id","cell_id","siteid"}
        d.to_csv(OUT/(k+".csv"),index=False);sizes[k]=len(d)
    (OUT/"receipt.json").write_text(json.dumps(dict(status="COMPLETE",source=total,aggregate_only=True,rows=sizes,
        PR289_SHA256=SHA289,max_replay_error=float(out["replay"].max_error.max()),
        source_free_tests="PASS",external_experimental_inputs=False,age_assignment=False,fitness_estimated=False),indent=2)+"\n")
    print(json.dumps(sizes),flush=True)
if __name__=="__main__":
    if "--self-test" in sys.argv:self_test()
    else:main()
