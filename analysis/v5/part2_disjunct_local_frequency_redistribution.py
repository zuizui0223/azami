"""Own S2: geographic-standardized frequency and climate displacement vectors."""
import json,sys
from pathlib import Path
from itertools import combinations
import numpy as np
import pandas as pd
from scipy.stats import spearmanr
from analysis.v5.part2_disjunct_head_space_modules import (
 ROOT,TRAITS,AXES,TOL,DISTANCES,BANDS,STEP,H,CASE,SUBS,MODULES,STATE,LEVELS,
 checked,core,membership,wgt,band,summarize_partition,replay
)
from analysis.v5.part2_disjunct_outline_variance_context import (
 grid_lookup,contexts,stats,mix,ess,observer_ess
)
OUT=ROOT/"part2_disjunct_local_frequency_redistribution"
SHA285="dba89dbaf1054fedf99017db3fbd805c893656bddf3c62214ed4169ff725edf5"
SHA284="01131c07a0492ff3edfdeabaad9a978d6fd7a07633bb3f87996ba43e578b30a3"
K=CASE+["assignment"]
CONTEXTS=("cell5","cell1","cell1_month")
ALL_CONTEXTS=("raw",)+CONTEXTS
STATE_NAMES=["|".join(LEVELS[i] for i in st) for st in STATE]

def tv(v):return .5*float(np.abs(v).sum())
def cosine(a,b):
    n=float(np.linalg.norm(a)*np.linalg.norm(b))
    return float(np.clip(a@b/n,-1,1)) if n>1e-15 else np.nan

def project(z,ix):
    return z.reshape(z.shape[:-1]+(3,3,3)).sum(axis=tuple(z.ndim-1+i for i in range(3) if i not in ix)).reshape(z.shape[:-1]+(3**len(ix),))

def frequency(state,w):
    return np.bincount(state,weights=w,minlength=27)

def context_frequency(k,n,state,w,mass):
    p=np.bincount(27*k+state,weights=w,minlength=27*n).reshape(n,27)
    np.testing.assert_allclose(p.sum(axis=1),mass,atol=TOL)
    return np.divide(p,mass[:,None],out=np.zeros_like(p),where=mass[:,None]>0)

def common_context(y,u,g,w0,w1):
    _,k=np.unique(g,return_inverse=True);n=int(k.max()+1)
    p,mu0,C0,r0,o0=stats(y,w0,u,k,n)
    q,mu1,C1,r1,o1=stats(y,w1,u,k,n)
    valid=(p>0)&(q>0)&(r0>=5-TOL)&(r1>=5-TOL)&(o0>=5-TOL)&(o1>=5-TOL)
    m=np.minimum(p,q)*valid;mass=float(m.sum())
    info=dict(groups=n,eligible_groups=int(valid.sum()),common_mass=mass)
    if mass<=0:
        return info|dict(status="no_shared_context"),None
    m/=mass
    a=w0*np.divide(m,p,out=np.zeros(n),where=p>0)[k]
    b=w1*np.divide(m,q,out=np.zeros(n),where=q>0)[k]
    np.testing.assert_allclose([a.sum(),b.sum()],[1,1],atol=TOL)
    np.testing.assert_allclose(np.bincount(k,weights=a,minlength=n),m,atol=TOL)
    np.testing.assert_allclose(np.bincount(k,weights=b,minlength=n),m,atol=TOL)
    er0,er1,eo0,eo1=ess(a),ess(b),observer_ess(a,u),observer_ess(b,u)
    info.update(reference_record_ess=er0,target_record_ess=er1,reference_observer_ess=eo0,target_observer_ess=eo1)
    ok=mass>=.10-TOL and min(er0,er1,eo0,eo1)>=20-TOL
    info["status"]="descriptive" if ok else "insufficient_common_context"
    if not ok:return info,None
    return info,(a,b,k,m,p,q,mix(m,mu0,C0),mix(m,mu1,C1))

def emit(meta,context,y,x,state,w0,w1,out,raw=None,local=None):
    f0=frequency(state,w0);f1=frequency(state,w1);delta=f1-f0
    np.testing.assert_allclose([f0.sum(),f1.sum(),delta.sum()],[1,1,0],atol=TOL)
    c0=w0@x;c1=w1@x;clim=c1-c0
    tr0=w0@y;tr1=w1@y
    m=dict(**meta,context=context,status="descriptive")
    for axis,a,b in zip(AXES,c0,c1):
        out["climate"].append(dict(**m,axis=axis,reference=float(a),target=float(b),delta=float(b-a)))
    for trait,a,b in zip(TRAITS,tr0,tr1):
        out["means"].append(dict(**m,trait=trait,reference=float(a),target=float(b),delta=float(b-a)))
    for st,a,b in zip(STATE_NAMES,f0,f1):
        out["states"].append(dict(**m,state=st,reference=float(a),target=float(b),delta=float(b-a)))
    if local is not None:
        k,mass,p,q,base0,base1=local
        local_delta=context_frequency(k,len(mass),state,base1,q)-context_frequency(k,len(mass),state,base0,p)
        np.testing.assert_allclose(mass@local_delta,delta,atol=TOL)
    for ix,mod in zip(SUBS,MODULES):
        z=project(delta,ix);t=tv(z)
        r=dict(**m,module=mod,dimensions=len(ix),categorical_TV=t,centroid_distance=float(np.linalg.norm((tr1-tr0)[list(ix)])),
               climate_norm=float(np.linalg.norm(clim)))
        if raw is not None:
            old=project(raw[0],ix);den=tv(old)
            r.update(raw_TV=den,TV_ratio=t/den if den>1e-15 else np.nan,
              frequency_direction_cosine=cosine(old,z),climate_direction_cosine=cosine(raw[1],clim))
        if local is not None:
            v=project(local_delta,ix)
            mean_tv=float(mass@(.5*np.abs(v).sum(1)))
            assert t<=mean_tv+TOL
            r.update(mean_local_TV=mean_tv,cancellation=1-t/mean_tv if mean_tv>1e-15 else np.nan)
        out["metrics"].append(r)
    return delta,clim

def unsupported(meta,context,out,status):
    m=dict(**meta,context=context,status=status)
    for axis in AXES:out["climate"].append(dict(**m,axis=axis))
    for trait in TRAITS:out["means"].append(dict(**m,trait=trait))
    for st in STATE_NAMES:out["states"].append(dict(**m,state=st))
    for ix,mod in zip(SUBS,MODULES):out["metrics"].append(dict(**m,module=mod,dimensions=len(ix)))

def output_group(meta,j,y,x,u,state,cut,wt,mem,ctx,ps,pt,pm,pc,pv,out):
    key=tuple(meta[k] for k in K)
    err=0.;weights={};supported=True
    for arm,part in (("target_core",mem[j]),("target_exterior",1-mem[j])):
        info,_=band(y[j],wt,u[j],cut,part);out["support"].append(dict(**meta,arm=arm,**info))
        old=ps.loc[key+(arm,)]
        err=max(err,replay([info[k] for k in ("mass","record_ess","observer_ess","supported")],
                           [old[k] for k in ("mass","record_ess","observer_ess","supported")]))
        supported=supported and info["supported"]
        if info["supported"]:
            w=wt*part;w/=w.sum();weights[arm]=w
            f=frequency(state[j],w)
            err=max(err,replay(f,[pt.loc[key+(arm,t),"frequency"] for t in STATE_NAMES]))
    if not supported:
        for context in ALL_CONTEXTS:
            out["context_support"].append(dict(**meta,context=context,status="unsupported_band"))
            unsupported(meta,context,out,"unsupported_band")
        out["replay"].append(dict(**meta,max_error=err));return
    yy,xx,uu,st=y[j],x[j],u[j],state[j]
    a,b=weights["target_core"],weights["target_exterior"]
    raw=emit(meta,"raw",yy,xx,st,a,b,out)
    out["context_support"].append(dict(**meta,context="raw",status="descriptive"))
    for mod,r in zip(MODULES,out["metrics"][-7:]):
        err=max(err,replay(r["categorical_TV"],pm.loc[key+(mod,),"categorical_TV"]))
    if meta["assignment"]=="soft":
        for i,ax in enumerate(AXES):
            q=pc.loc[tuple(meta[k] for k in CASE)+(ax,)]
            err=max(err,replay([a@xx[:,i],b@xx[:,i],raw[1][i]],
                [q.core_mean,q.exterior_mean,q.exterior_minus_core]))
    for context in CONTEXTS:
        info,z=common_context(yy,uu,ctx[context][j],a,b)
        q=pv.loc[key+(context,MODULES[-1])]
        assert q.status==info["status"],(meta,context,q.status,info["status"])
        fields=("groups","eligible_groups","common_mass","reference_record_ess","target_record_ess",
                "reference_observer_ess","target_observer_ess")
        err=max(err,replay([info.get(k,np.nan) for k in fields],[q[k] for k in fields]))
        out["context_support"].append(dict(**meta,context=context,**info))
        if z is None:
            unsupported(meta,context,out,info["status"]);continue
        w0,w1,k,m,p0,p1,c,d=z
        # Verify every projection trace against PR284, not just joint trace.
        for ix,mod in zip(SUBS,MODULES):
            q=pv.loc[key+(context,mod)]
            for i,name in enumerate(("within","between","total")):
                v=float(np.trace(c[i][np.ix_(ix,ix)]));t=float(np.trace(d[i][np.ix_(ix,ix)]))
                err=max(err,replay([v,t,t-v],[q[name+"_reference"],q[name+"_target"],q[name+"_delta"]]))
        emit(meta,context,yy,xx,st,w0,w1,out,raw=raw,local=(k,m,p0,p1,a,b))
    out["replay"].append(dict(**meta,max_error=err))

def pair_tables(out):
    s=out["states"].pivot(index=K+["context"],columns="state",values="delta")[STATE_NAMES]
    c=out["climate"].pivot(index=K+["context"],columns="axis",values="delta")[list(AXES)]
    r=out["context_support"].query('status=="descriptive"')
    group=["species","distance_km","weight","hdr","assignment","context"]
    pairs=[];ranks=[]
    for key,g in r.groupby(group,sort=True):
        ids=sorted(g.target_group)
        ix=[tuple(g[g.target_group==i].iloc[0][k] for k in K+["context"]) for i in ids]
        for sub,mod in zip(SUBS,MODULES):
            z=[project(s.loc[k].to_numpy(float),sub) for k in ix]
            v=[c.loc[k].to_numpy(float) for k in ix]
            ri=[k[:-1]+("raw",) for k in ix]
            zz=[project(s.loc[k].to_numpy(float),sub) for k in ri]
            vv=[c.loc[k].to_numpy(float) for k in ri]
            rr=[]
            for i,j in combinations(range(len(ids)),2):
                a=dict(zip(group,key),module=mod,component_a=ids[i],component_b=ids[j],
                    climate_cosine=cosine(v[i],v[j]),frequency_cosine=cosine(z[i],z[j]),
                    raw_climate_cosine=cosine(vv[i],vv[j]),raw_frequency_cosine=cosine(zz[i],zz[j]))
                rr.append(a);pairs.append(a)
            def rank(a,b):
                if len(rr)<3:return np.nan
                x=np.array([v[a] for v in rr]);y=np.array([v[b] for v in rr]);good=np.isfinite(x)&np.isfinite(y)
                return float(spearmanr(x[good],y[good]).statistic) if good.sum()>=3 and np.unique(x[good]).size>1 and np.unique(y[good]).size>1 else np.nan
            ranks.append(dict(zip(group,key),module=mod,components=len(ids),pairs=len(rr),rho=rank("climate_cosine","frequency_cosine"),
                 raw_same_roster_rho=rank("raw_climate_cosine","raw_frequency_cosine")))
    return pd.DataFrame(pairs),pd.DataFrame(ranks)

def self_test():
    rng=np.random.default_rng(20261212)
    n=300;y=rng.normal(size=(n,3));g=np.repeat(np.arange(3),100);u=np.arange(n)
    w=np.ones(n)/n
    # Pure composition difference with identical conditional weights.
    a=w*np.repeat([.5,1,1.5],100);b=w*np.repeat([1.5,1,.5],100)
    info,z=common_context(y,u,g,a,b)
    assert info["status"]=="descriptive" and z is not None
    np.testing.assert_allclose(z[0],z[1],atol=TOL)
    st=rng.integers(0,27,n)
    f=frequency(st,w);np.testing.assert_allclose(f.sum(),1,atol=TOL)
    for ix in SUBS:
        np.testing.assert_allclose(project(f,ix).sum(),1,atol=TOL)
        np.testing.assert_allclose(project(np.stack([f,f]),ix).sum(1),[1,1],atol=TOL)
    m=np.array([.5,.5]);d=np.stack([f,-f])
    np.testing.assert_allclose(tv(m@d),0,atol=TOL)
    assert tv(d[0])>0
    print("PASS common-context pure composition, projected simplex and cancellation",flush=True)

def main():
    self_test()
    from analysis.v5 import part2_global_bio4_direction as G
    from analysis.v5 import part2_unconditioned_niche_phenotype as U
    A,N,T,F,R=G.A,G.N,G.T,G.F,G.R
    assert U.G.H==H and U.G.STEP==STEP
    with checked("pr285_reference.zip",SHA285) as z:
        assert json.load(z.open("receipt.json"))["source"]==161089
        old={k:pd.read_csv(z.open(k+".csv")) for k in ("components","coverage","support","states","metrics","original_history","original_distance","original_climate")}
    with checked("pr284_reference.zip",SHA284) as z:
        assert json.load(z.open("receipt.json"))["source"]==161089
        v=pd.read_csv(z.open("variance.csv"))
    ps=old["support"].set_index(K+["arm"])
    pt=old["states"].set_index(K+["arm","state"])
    pm=old["metrics"].query('contrast=="exterior_vs_core"').set_index(K+["module"])
    pc=old["original_climate"].query('comparison=="introduced_component"').set_index(CASE+["axis"])
    pv=v.query('background=="buffer200km" and contrast=="exterior_vs_core" and standardization=="common_context" and context in @CONTEXTS').set_index(K+["context","module"])
    assert all(q.index.is_unique for q in (ps,pt,pm,pc,pv))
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






    out={k:[] for k in ("coverage","components","support","context_support","climate","means","states","metrics","replay")}
    total=0
    for sp,g in wild.groupby("taxon_name",sort=True):
        env,_=N._background_species_audit(auth,land.dropna(subset=list(N.VARIABLES)),sp,land)
        sn,si,_,x0,x1=T.cohort(sp,g.sort_values("obs_id",kind="stable"),env,ref_ids)
        n,m=len(sn),len(si);total+=n+m
        assert (n,m)=={"Cirsium arvense":(45875,40577),"Cirsium vulgare":(30560,44077)}[sp]
        frame=pd.concat((sn,si),ignore_index=True)
        y0,y1=F.zscale(sn[R.cols()].to_numpy(float),si[R.cols()].to_numpy(float))
        y=np.vstack((y0,y1));cut=np.quantile(y0,[.2,.8],axis=0)
        x=np.vstack((x0,x1));a,b,_=U.pca3(x0,x1);pc3=np.vstack((a,b))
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
                            output_group(meta,j,y,x,u,state,cut,wt,mem,ctx,ps,pt,pm,pc,pv,out)
        print(sp,"local redistribution complete",flush=True)
    assert total==161089
    for name,keys,cols in (("components",["species","distance_km","range_state","component"],["records","observers","occupied_cells"]),
                           ("coverage",["species","distance_km","range_state"],["records","all_components","supported_components","supported_records","sparse_components","sparse_records"])):
        a=pd.DataFrame(out[name]).set_index(keys)[cols].sort_index();b=old[name].set_index(keys)[cols].sort_index()
        pd.testing.assert_frame_equal(a,b,check_dtype=False)
    out={k:pd.DataFrame(v) for k,v in out.items()}
    assert len(out["support"])==416 and len(out["context_support"])==832 and len(out["replay"])==208
    assert len(out["states"])==832*27 and len(out["metrics"])==832*7
    assert len(out["climate"])==832*5 and len(out["means"])==832*3
    out["pairs"],out["ranks"]=pair_tables(out)
    for name in ("original_history","original_distance"):out[name]=old[name]
    assert out["replay"].max_error.max()<TOL
    sizes={}
    for k,d in out.items():
        assert not set(d)&{"latitude","longitude","user_id","obs_id","cell_id","siteid"}
        d.to_csv(OUT/(k+".csv"),index=False);sizes[k]=len(d)
    (OUT/"receipt.json").write_text(json.dumps(dict(status="COMPLETE",source=total,aggregate_only=True,rows=sizes,
        PR285_SHA256=SHA285,PR284_SHA256=SHA284,max_replay_error=float(out["replay"].max_error.max()),
        source_free_tests="PASS",external_experimental_inputs=False,age_assignment=False,fitness_estimated=False),indent=2)+"\n")
    print(json.dumps(sizes),flush=True)
if __name__=="__main__":
    if "--self-test" in sys.argv:self_test()
    else:main()
