"""Final fixed occupied-climate sensitivity: joint phenotype and module repertoire."""
import json,sys
from pathlib import Path
import numpy as np
import pandas as pd
from analysis.v5.part2_disjunct_head_space_modules import (
 ROOT,TRAITS,TOL,DISTANCES,BANDS,STEP,H,CASE,SUBS,MODULES,STATE,LEVELS,
 checked,core,membership,wgt,summary,band,profile,compare,summarize_partition,replay
)
from analysis.v5.part2_disjunct_outline_variance_context import grid_lookup
OUT=ROOT/"part2_disjunct_hard_climate_repertoire"
SHA282="3a4e3fb10a423b989f832b78c3cc6f2557a3b0c426e3e2d0260c95aa42872250"
SHA284="01131c07a0492ff3edfdeabaad9a978d6fd7a07633bb3f87996ba43e578b30a3"
ASSIGN=("soft","hard_grid")
ARMS=("native_all","native_core","target_all","target_core","target_exterior")
REPERTOIRE=("native_all","target_all","target_core","target_exterior")
CONTRASTS=(("exterior_vs_core","target_core","target_exterior"),
 ("whole_vs_native","native_all","target_all"),("exterior_vs_native","native_all","target_exterior"),
 ("core_vs_native_core","native_core","target_core"),("core_vs_native_all","native_all","target_core"))
K=CASE+["assignment"]
DENSITY_FIELDS=("TV","overlap","volume_ratio","target_mass_in_reference_HDR","reference_mass_in_target_HDR",
 "target_shared_volume","reference_shared_volume","HDR_Jaccard","reference_HDR_mass","target_HDR_mass",
 "reference_HDR_cells","target_HDR_cells","intersection_cells","target_unshared_volume","reference_unshared_volume")
MOMENT_FIELDS=("trace_reference","trace_target","trace_delta","trace_ratio","centroid_distance","categorical_TV",
 "covariance_det_reference","covariance_det_target","covariance_frobenius_change","eigen_min_reference",
 "eigen_min_target","eigen_max_reference","eigen_max_target","delta_mean_chroma","delta_mean_angle","delta_mean_outline")

def bounds(t,h):
    assert 0<h<=1+TOL and -TOL<=t<=1+TOL
    return max(0.,1-(1-t)/h),min(1.,t/h)

def self_test():
    # Bounds are sharp for arbitrary two-group probability mixtures.
    rng=np.random.default_rng(20261212)
    for h,e,c in rng.random((300,3)):
        t=h*e+(1-h)*c;l,v=bounds(t,h)
        assert l-TOL<=e<=v+TOL
    assert bounds(.96,1)==(.96,.96)
    for dim in (1,2,3):
        lo=np.full(dim,-1);mask=np.ones((3,)*dim,bool)
        a=np.vstack([np.zeros(dim),np.full(dim,30.)])
        assert np.array_equal(grid_lookup(a,lo,mask),[True,False])
    print("PASS mixture bounds and fixed trait/grid membership in every projection",flush=True)

def climate_density(U,z,w):
    try:return U.hdr(z,w)
    except ValueError as e:
        if "lattice memory gate" not in str(e):raise
        return None

def prepare(U,y,pc,ni,wr,cut):
    a=profile(U,y[ni],wr,cut,normalize=False)
    c=climate_density(U,pc[ni],wr)
    return a,c

def emit(U,meta,y,pc,u,cut,ni,j,wr,wt,mem,native,clim_native,pm,ps,pt,pv,out):
    key=tuple(meta[k] for k in CASE)
    ass=meta["assignment"]
    params={"native_all":(ni,wr,True),"target_all":(j,wt,True)}
    err=0.
    supports={}
    for arm,ix,w,part in (("native_core",ni,wr,mem[ni]),("native_exterior",ni,wr,1-mem[ni]),
                           ("target_core",j,wt,mem[j]),("target_exterior",j,wt,1-mem[j])):
        s,_=band(y[ix],w,u[ix],cut,part)
        supports[arm]=s
        out["support"].append(dict(**meta,arm=arm,**s))
        fields=("mass","record_ess","observer_ess","supported")
        if arm.startswith("target_"):
            old=ps.loc[key+(ass,arm.removeprefix("target_"))]
            err=max(err,replay([s[k] for k in fields],[old[k] for k in fields]))
        if ass=="soft":
            old=pt.loc[key]
            err=max(err,replay([s[k] for k in fields],[old[arm+"_"+k] for k in fields]))
        if arm!="native_exterior":
            params[arm]=(ix,w*part,s["supported"])
    np.testing.assert_allclose([supports["native_core"]["mass"]+supports["native_exterior"]["mass"],
      supports["target_core"]["mass"]+supports["target_exterior"]["mass"]],1,atol=TOL)
    p={"native_all":native}
    for name in ARMS:
        ix,w,ok=params[name]
        if name!="native_all":
            p[name]=profile(U,y[ix],w,cut,normalize=name in ("native_core","target_core","target_exterior")) if ok else None
        a=p[name]
        for st in STATE:
            out["states"].append(dict(**meta,arm=name,state="|".join(LEVELS[i] for i in st),
                frequency=float(a["state"][st]) if a is not None else np.nan,
                status="descriptive" if a is not None else "unsupported_band"))
    for contrast,an,bn in CONTRASTS:
        a,b=p[an],p[bn];rows=[]
        for k,ix in enumerate(SUBS):
            row=dict(**meta,contrast=contrast,module=MODULES[k],dimensions=len(ix))
            if a is None or b is None:row["status"]="unsupported_band"
            else:row.update(compare(U,a,b,ix,k))
            if ass=="soft" and contrast!="core_vs_native_all":
                prior=pm.loc[key+(contrast,MODULES[k])]
                assert row["status"]==prior.status
                if row["status"]!="unsupported_band":
                    fields=MOMENT_FIELDS+(DENSITY_FIELDS if row["status"]=="descriptive" else ())
                    err=max(err,replay([row[v] for v in fields],[prior[v] for v in fields]))
            if contrast=="exterior_vs_core" and a is not None and b is not None:
                prior=pv.loc[key+(ass,MODULES[k])]
                err=max(err,replay([row[v] for v in ("trace_reference","trace_target","trace_delta")],
                    [prior[v] for v in ("total_reference","total_target","total_delta")]))
            rows.append(row);out["metrics"].append(row)
        if all(r["status"]=="descriptive" for r in rows):
            assert all(r["TV"]<=rows[-1]["TV"]+TOL and r["categorical_TV"]<=rows[-1]["categorical_TV"]+TOL for r in rows)
    results={}
    for arm in REPERTOIRE:
        ix,w,ok=params[arm]
        a=p[arm]
        if ok:w=w/w.sum()
        for k,sub in enumerate(SUBS):
            row=dict(**meta,arm=arm,module=MODULES[k],dimensions=len(sub))
            if not ok:row["status"]="unsupported_band"
            elif a["density"] is None or native["density"] is None:row["status"]="lattice_memory_gate"
            else:
                nr=native["density"][k];tar=a["density"][k]
                geom=U.geometry(nr,tar)
                point=grid_lookup(y[ix][:,list(sub)],nr[0],nr[3])
                row.update(status="descriptive",smoothed_mass=geom["target_mass_in_reference_HDR"],
                    measured_grid_mass=float(w@point),density_overlap=geom["overlap"],volume_ratio=geom["volume_ratio"])
            results[(arm,k)]=row;out["repertoire"].append(row)
        crow=dict(**meta,arm=arm)
        if not ok:crow["status"]="unsupported_band"
        else:
            c=clim_native if arm=="native_all" else climate_density(U,pc[ix],w)
            if c is None or clim_native is None:crow["status"]="lattice_memory_gate"
            else:crow.update(status="descriptive",**U.geometry(clim_native,c))
        out["climate_geometry"].append(crow)
    h=supports["target_exterior"]["mass"]
    for k in range(7):
        r=results[("target_all",k)];e=results[("target_exterior",k)];c=results[("target_core",k)]
        if r["status"]==e["status"]=="descriptive":
            for field in ("smoothed_mass","measured_grid_mass"):
                low,high=bounds(r[field],h)
                assert low-TOL<=e[field]<=high+TOL
                if c["status"]=="descriptive":
                    err=max(err,replay(r[field],(1-h)*c[field]+h*e[field]))
                if abs(h-1)<TOL:err=max(err,replay(r[field],e[field]))
    out["replay"].append(dict(**meta,max_error=err))

def main():
    self_test()
    from analysis.v5 import part2_global_bio4_direction as G
    from analysis.v5 import part2_unconditioned_niche_phenotype as U
    A,N,T,F,R=G.A,G.N,G.T,G.F,G.R
    assert U.G.H==H and U.G.STEP==STEP
    with checked("pr282_reference.zip",SHA282) as z:
        assert json.load(z.open("receipt.json"))["source"]==161089
        old={k:pd.read_csv(z.open(k+".csv")) for k in ("components","coverage","support","metrics","history","distance","climate")}
    with checked("pr284_reference.zip",SHA284) as z:
        assert json.load(z.open("receipt.json"))["source"]==161089
        s=pd.read_csv(z.open("support.csv"))
        v=pd.read_csv(z.open("variance.csv"))
    ps=s.query('background=="buffer200km" and arm in ["core","exterior"]').set_index(CASE+["assignment","arm"])
    pv=v.query('background=="buffer200km" and contrast=="exterior_vs_core" and context=="joint_states" and standardization=="raw"').set_index(CASE+["assignment","module"])
    pt=old["support"].query('comparison=="introduced_component"').set_index(CASE)
    pm=old["metrics"].query('comparison=="introduced_component"').set_index(CASE+["contrast","module"])
    assert len(ps)==416 and len(pt)==104 and len(pm)==2912
    assert all(d.index.is_unique for d in (ps,pv,pt,pm))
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





    out={k:[] for k in ("coverage","components","support","metrics","states","repertoire","climate_geometry","replay")}
    total=0
    for sp,g in wild.groupby("taxon_name",sort=True):
        env,_=N._background_species_audit(auth,land.dropna(subset=list(N.VARIABLES)),sp,land)
        sn,si,_,x0,x1=T.cohort(sp,g.sort_values("obs_id",kind="stable"),env,ref_ids)
        n,m=len(sn),len(si);total+=n+m
        assert (n,m)=={"Cirsium arvense":(45875,40577),"Cirsium vulgare":(30560,44077)}[sp]
        frame=pd.concat((sn,si),ignore_index=True)
        y0,y1=F.zscale(sn[R.cols()].to_numpy(float),si[R.cols()].to_numpy(float))
        y=np.vstack((y0,y1));cut=np.quantile(y0,[.2,.8],axis=0)
        a,b,_=U.pca3(x0,x1);pc=np.vstack((a,b))
        _,u=np.unique(frame.user_id.astype(str),return_inverse=True)
        ni,ii=np.arange(n),np.arange(n,n+m)
        cached={}
        for mode in ("record","observer"):
            wr=wgt(u[ni],mode)
            na,cl=prepare(U,y,pc,ni,wr,cut)
            for hdr in BANDS:
                lo,c,expected=core(U,pc[ni],wr,hdr);mem=membership(pc,lo,c)
                np.testing.assert_allclose(wr@mem[ni],expected,atol=TOL)
                cached[(mode,hdr)]=(wr,na,cl,mem,grid_lookup(pc,lo,c).astype(float))
        for d in DISTANCES:
            summarize_partition(sp,d,"native",ni,frame,u,out)
            ig=summarize_partition(sp,d,"introduced",ii,frame,u,out)
            for mode in ("record","observer"):
                for hdr in BANDS:
                    wr,na,cl,soft,hard=cached[(mode,hdr)]
                    for gid,j in ig.items():
                        wt=wgt(u[j],mode)
                        for assignment,mem in (("soft",soft),("hard_grid",hard)):
                            meta=dict(species=sp,comparison="introduced_component",distance_km=d,target_group=gid,
                                      weight=mode,hdr=hdr,assignment=assignment)
                            emit(U,meta,y,pc,u,cut,ni,j,wr,wt,mem,na,cl,pm,ps,pt,pv,out)
        print(sp,"direct hard-climate joint repertoire complete",flush=True)
    assert total==161089
    for name,keys,cols in (("components",["species","distance_km","range_state","component"],["records","observers","occupied_cells"]),
                           ("coverage",["species","distance_km","range_state"],["records","all_components","supported_components","supported_records","sparse_components","sparse_records"])):
        a=pd.DataFrame(out[name]).set_index(keys)[cols].sort_index();b=old[name].set_index(keys)[cols].sort_index()
        pd.testing.assert_frame_equal(a,b,check_dtype=False)
    out={k:pd.DataFrame(v) for k,v in out.items()}
    assert len(out["support"])==208*4 and len(out["metrics"])==208*5*7 and len(out["states"])==208*5*27
    assert len(out["repertoire"])==208*4*7 and len(out["climate_geometry"])==208*4 and len(out["replay"])==208
    assert out["replay"].max_error.max()<TOL
    # Full one-to-one join, preserve unsupported results instead of dropping.
    q=out["repertoire"].pivot(index=CASE+["arm","module","dimensions"],columns="assignment",values=["status","smoothed_mass","measured_grid_mass","density_overlap","volume_ratio"])
    q.columns=["_".join(v) for v in q.columns];q=q.reset_index()
    for name in ("smoothed_mass","measured_grid_mass","density_overlap","volume_ratio"):
        q[name+"_hard_minus_soft"]=pd.to_numeric(q[name+"_hard_grid"])-pd.to_numeric(q[name+"_soft"])
    out["paired_repertoire"]=q
    assert len(q)==104*4*7
    for name in ("history","distance","climate"):out["original_"+name]=old[name]
    sizes={}
    for k,d in out.items():
        assert not set(d)&{"latitude","longitude","user_id","obs_id","cell_id","siteid"}
        d.to_csv(OUT/(k+".csv"),index=False);sizes[k]=len(d)
    (OUT/"receipt.json").write_text(json.dumps(dict(status="COMPLETE",source=total,aggregate_only=True,rows=sizes,
        PR282_SHA256=SHA282,PR284_SHA256=SHA284,max_replay_error=float(out["replay"].max_error.max()),
        source_free_tests="PASS",climate_HDR=[.95,.99],trait_HDR=.95,trait_grid_membership_is_not_density=True,
        age_assignment=False,weak_background_not_retested=True),indent=2)+"\n")
    print(json.dumps(sizes),flush=True)
if __name__=="__main__":
    if "--self-test" in sys.argv:self_test()
    else:main()
