"""Continuous joint climate/trait geometry on original PR289/290 support."""
import json,sys
from pathlib import Path
import numpy as np
import pandas as pd
from analysis.v5 import part2_disjunct_residual_geography as R290
from analysis.v5.part2_disjunct_residual_geography import (
 ROOT,TRAITS,TOL,DISTANCES,BANDS,STEP,H,CASE,SUBS,MODULES,STATE,LEVELS,
 K,CONTEXTS,STATE_NAMES,checked,core,membership,wgt,band,summarize_partition,
 replay,grid_lookup,contexts,stats,ess,observer_ess,project,frequency,tv,common_context,
 SHA289,PARTS,FIELDS
)
from analysis.v5 import part2_common_phenotype_niche as C
from analysis.v5.part2_phenotype_conditioned_climate import Lattice,bounds
U=C.U
OUT=ROOT/"part2_continuous_geography_hypervolume"
SHA290="ebdb66772c037423323c621be129d5e66e0a7e94eef5f97f12f066f4279ef036"
SHA285="dba89dbaf1054fedf99017db3fbd805c893656bddf3c62214ed4169ff725edf5"
SPACES=("trait3","annual3")

def close(a,b):
    np.testing.assert_allclose(a,b,atol=TOL,rtol=TOL)

def split_weights(a,b,z,mass):
    w0,w1,k,m,p,q,_,_=z
    eligible=m>0;shared=(p>0)&(q>0);poor=shared&~eligible;one=(p>0)^(q>0)
    c0=mass*w0;c1=mass*w1
    A=np.stack((c0,(a-c0)*eligible[k],a*poor[k],a*one[k]))
    B=np.stack((c1,(b-c1)*eligible[k],b*poor[k],b*one[k]))
    # remove only floating-point negative zero; preserve closure against raw.
    assert min(A.min(),B.min())>=-TOL
    A=np.maximum(A,0);B=np.maximum(B,0)
    close(A.sum(0),a);close(B.sum(0),b)
    close([A[0].sum(),B[0].sum()],[mass,mass])
    return A,B

def subdensity(L,w,part):
    ratio=np.divide(part,w,out=np.zeros_like(part),where=w>0)
    assert np.isfinite(ratio).all() and ratio.min()>=0
    d=L.smooth(ratio);close(d.sum(),part.sum())
    return d

def geometry(L0,L1,p,q):
    g=U.geometry(C.pack(L0,p),C.pack(L1,q))
    v=g["volume_ratio"];h=g["reference_shared_volume"];loss=1-h;gain=v-h;repl=min(loss,gain)
    close(loss+gain,2*repl+max(v-1,0)+max(1-v,0))
    g.update(loss_volume=loss,gain_volume=gain,replacement=repl,expansion=max(v-1,0),
             contraction=max(1-v,0))
    for axis in range(3):
        ps=p.sum(axis=tuple(i for i in range(3) if i!=axis));qs=q.sum(axis=tuple(i for i in range(3) if i!=axis))
        x=np.arange(L0.lo[axis],L0.hi[axis])*STEP
        g[f"delta_mean_axis{axis}"]=float((qs-ps)@x)
        g[f"W1_axis{axis}"]=float(np.abs(np.cumsum(qs-ps)).sum()*STEP)
    return g

def continuous_parts(L0,L1,a,b,A,B):
    p,q=L0.p,L1.p;d=q-p;sign=np.sign(d);mid=(p+q)/2;T=.5*float(np.abs(d).sum())
    center0=float(np.sum(mid*sign))
    # Integrate one mass component at a time, not a giant joint six-dimensional lattice.
    sum0=np.zeros_like(p);sum1=np.zeros_like(q);rows=[];common=None
    for k,part in enumerate(PARTS):
        x=subdensity(L0,a,A[k]);y=subdensity(L1,b,B[k]);sum0+=x;sum1+=y
        ma=float(A[k].sum());mb=float(B[k].sum());raw=.5*float(np.sum((y-x)*sign))
        centered=raw-.5*(mb-ma)*center0
        rows.append(dict(part=part,reference_mass=ma,target_mass=mb,raw_TV=T,aligned=raw,centered_aligned=centered,
                         aligned_share=raw/T if T>1e-15 else np.nan,
                         centered_share=centered/T if T>1e-15 else np.nan))
        if k==0:
            assert min(ma,mb)>0
            common=(x/ma,y/mb)
    close(sum0,p);close(sum1,q)
    close([sum(v["aligned"] for v in rows),sum(v["centered_aligned"] for v in rows)],[T,T])
    return common,rows

def output(meta,j,y,e,u,state,cut,wt,mem,ctx,ps,pt,pc,pm,pmean,p290,p285,out):
    key=tuple(meta[k] for k in K);err=0.;weights={}
    for arm,part in (("target_core",mem[j]),("target_exterior",1-mem[j])):
        info,_=band(y[j],wt,u[j],cut,part)
        old=ps.loc[key+(arm,)]
        err=max(err,replay([info[k] for k in ("mass","record_ess","observer_ess","supported")],
                           [old[k] for k in ("mass","record_ess","observer_ess","supported")]))
        if info["supported"]:
            w=wt*part;w/=w.sum();weights[arm]=w
    both=len(weights)==2
    assert (pc.loc[key+("raw",)].status=="descriptive")==both
    supports={};parts={}
    if both:
        a,b=weights["target_core"],weights["target_exterior"]
        for f,w in (("reference",a),("target",b)):
            err=max(err,replay(frequency(state[j],w),[pt.loc[key+("raw",st),f] for st in STATE_NAMES]))
    for context in CONTEXTS:
        prior=pc.loc[key+(context,)]
        if not both:
            assert prior.status=="unsupported_band"
            info=dict(status="unsupported_band");z=None
        else:
            info,z=common_context(y[j],u[j],ctx[context][j],a,b)
            assert info["status"]==prior.status
            err=max(err,replay([info.get(k,np.nan) for k in FIELDS],[prior[k] for k in FIELDS]))
            if z is not None:
                m=info["common_mass"];A,B=split_weights(a,b,z,m)
                for k,part in enumerate(PARTS):
                    old=p290.loc[key+(context,part)]
                    err=max(err,replay([A[k].sum(),B[k].sum()],[old.reference_mass,old.target_mass]))
                for f,w in (("reference",z[0]),("target",z[1])):
                    err=max(err,replay(frequency(state[j],w),[pt.loc[key+(context,st),f] for st in STATE_NAMES]))
                parts[context]=(A,B,m)
        out["support"].append(dict(**meta,context=context,**info))
        supports[context]=info
    for space,values in zip(SPACES,(y[j],e[j])):
        if not both:
            for context in ("raw",)+CONTEXTS:
                out["geometry"].append(dict(**meta,space=space,context=context,status="unsupported_band"))
            continue
        try:
            ext=bounds(values);L0=Lattice(values,a,ext);L1=Lattice(values,b,ext)
        except ValueError as exc:
            if "lattice memory gate" not in str(exc):raise
            for context in ("raw",)+CONTEXTS:
                out["geometry"].append(dict(**meta,space=space,context=context,status="lattice_memory_gate" if context=="raw" or context in parts else supports[context]["status"]))
            continue
        raw=geometry(L0,L1,L0.p,L1.p)
        if space=="trait3":
            prior=p285.loc[key]
            assert prior.status=="descriptive"
            err=max(err,replay([raw[k] for k in U.METRICS],[prior[k] for k in U.METRICS]))
            err=max(err,replay([raw[f"delta_mean_axis{i}"] for i in range(3)],[pmean.loc[key+("raw",t),"delta"] for t in TRAITS]))
        out["geometry"].append(dict(**meta,space=space,context="raw",status="descriptive",**raw))
        rd=L1.p-L0.p
        for context in CONTEXTS:
            if context not in parts:
                out["geometry"].append(dict(**meta,space=space,context=context,status=supports[context]["status"]))
                continue
            A,B,m=parts[context]
            (p,q),rows=continuous_parts(L0,L1,a,b,A,B)
            g=geometry(L0,L1,p,q);d=q-p
            if space=="trait3":
                err=max(err,replay([g[f"delta_mean_axis{i}"] for i in range(3)],[pmean.loc[key+(context,t),"delta"] for t in TRAITS]))
            den=float(np.linalg.norm(rd.ravel())*np.linalg.norm(d.ravel()))
            g.update(common_mass=m,raw_TV=raw["TV"],TV_ratio=g["TV"]/raw["TV"] if raw["TV"]>1e-15 else np.nan,
                density_direction_cosine=float(np.sum(rd*d)/den) if den>1e-15 else np.nan)
            out["geometry"].append(dict(**meta,space=space,context=context,status="descriptive",**g))
            for row in rows:out["parts"].append(dict(**meta,space=space,context=context,**row))
        del L0,L1
    out["replay"].append(dict(**meta,max_error=err))

def self_test():
    # Validate the actual empirical call signature, not only the numerical helpers.
    import ast,inspect
    tree=ast.parse(inspect.getsource(main))
    calls=[n for n in ast.walk(tree) if isinstance(n,ast.Call) and isinstance(n.func,ast.Name) and n.func.id=="output"]
    assert len(calls)==1
    for call in calls:
        inspect.signature(output).bind(*([None]*len(call.args)),**{k.arg:None for k in call.keywords})
        assert [v.id for v in call.args[-4:]]==["pmean","p290","p285","out"]
    rng=np.random.default_rng(20261213)
    n=200;y=rng.normal(size=(n,3));u=np.arange(n);grp=np.repeat(np.arange(5),40)
    a=np.repeat([.3,.2,.1,.4,0],40)/40;b=np.repeat([.1,.4,.1,0,.4],40)/40
    u[grp==2]=999
    info,z=common_context(y,u,grp,a,b)
    assert z is not None
    A,B=split_weights(a,b,z,info["common_mass"])
    close(A.sum(1),[.3,.2,.1,.4]);close(B.sum(1),[.3,.2,.1,.4])
    ext=bounds(y);L0=Lattice(y,a,ext);L1=Lattice(y,b,ext)
    (p,q),rows=continuous_parts(L0,L1,a,b,A,B)
    close(p,Lattice(y,z[0],ext).p);close(q,Lattice(y,z[1],ext).p)
    g=geometry(L0,L1,p,q);close(g["TV"],0)
    for _ in range(10):
        a=rng.random(n);b=rng.random(n);a/=a.sum();b/=b.sum()
        info,z=common_context(y,u,grp,a,b);assert z is not None
        A,B=split_weights(a,b,z,info["common_mass"])
        L0=Lattice(y,a,ext);L1=Lattice(y,b,ext)
        (p,q),rows=continuous_parts(L0,L1,a,b,A,B)
        close(p,Lattice(y,z[0],ext).p);close(q,Lattice(y,z[1],ext).p)
        g=geometry(L0,L1,p,q)
        close(g["TV"]+g["overlap"],1)
    print("PASS exact continuous KDE subdensity closure, original context weights, matched geometry and alignment",flush=True)

def main():
    self_test()
    from analysis.v5 import part2_global_bio4_direction as G
    from analysis.v5 import part2_unconditioned_niche_phenotype as U
    A,N,T,F,R=G.A,G.N,G.T,G.F,G.R
    assert U.G.H==H and U.G.STEP==STEP
    with checked("pr289_reference.zip",SHA289) as z:
        receipt=json.load(z.open("receipt.json"))
        assert receipt["source"]==161089 and receipt["aggregate_only"] and not receipt["external_experimental_inputs"]
        old={k:pd.read_csv(z.open(k+".csv"),float_precision="round_trip") for k in ("components","coverage","support","states","context_support","metrics","means","original_history","original_distance")}
    with checked("pr290_reference.zip",SHA290) as z:
        assert json.load(z.open("receipt.json"))["source"]==161089
        p290=pd.read_csv(z.open("mass.csv"),float_precision="round_trip").set_index(K+["context","part"])
    with checked("pr285_reference.zip",SHA285) as z:
        assert json.load(z.open("receipt.json"))["source"]==161089
        p285=pd.read_csv(z.open("metrics.csv"),float_precision="round_trip").query('contrast=="exterior_vs_core" and dimensions==3').set_index(K)
    assert p290.index.is_unique and len(p290)==1332 and p285.index.is_unique and len(p285)==208
    ps=old["support"].set_index(K+["arm"])
    pt=old["states"].set_index(K+["context","state"])
    pc=old["context_support"].set_index(K+["context"])
    pm=old["metrics"].set_index(K+["context","module"])
    pmean=old["means"].set_index(K+["context","trait"])
    assert all(q.index.is_unique for q in (ps,pt,pc,pm,pmean))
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







    out={k:[] for k in ("coverage","components","support","geometry","parts","replay")}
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
                            output(meta,j,y,pc3,u,state,cut,wt,mem,ctx,ps,pt,pc,pm,pmean,p290,p285,out)
        print(sp,"four-part geographic redistribution complete",flush=True)
    assert total==161089
    for name,keys,cols in (("components",["species","distance_km","range_state","component"],["records","observers","occupied_cells"]),
                           ("coverage",["species","distance_km","range_state"],["records","all_components","supported_components","supported_records","sparse_components","sparse_records"])):
        a=pd.DataFrame(out[name]).set_index(keys)[cols].sort_index();b=old[name].set_index(keys)[cols].sort_index()
        pd.testing.assert_frame_equal(a,b,check_dtype=False)
    out={k:pd.DataFrame(v) for k,v in out.items()}
    assert len(out["support"])==624 and len(out["replay"])==208
    assert len(out["geometry"])==208*4*2
    assert len(out["parts"])<=333*4*2 and len(out["parts"])%4==0
    for name in ("original_history","original_distance"):out[name]=old[name]
    assert out["replay"].max_error.max()<TOL
    sizes={}
    for k,d in out.items():
        assert not set(d)&{"latitude","longitude","user_id","obs_id","cell_id","siteid"}
        d.to_csv(OUT/(k+".csv"),index=False);sizes[k]=len(d)
    (OUT/"receipt.json").write_text(json.dumps(dict(status="COMPLETE",source=total,aggregate_only=True,rows=sizes,
        PR289_SHA256=SHA289,PR290_SHA256=SHA290,PR285_SHA256=SHA285,max_replay_error=float(out["replay"].max_error.max()),
        source_free_tests="PASS",external_experimental_inputs=False,age_assignment=False,fitness_estimated=False),indent=2)+"\n")
    print(json.dumps(sizes),flush=True)
if __name__=="__main__":
    if "--self-test" in sys.argv:self_test()
    else:main()
