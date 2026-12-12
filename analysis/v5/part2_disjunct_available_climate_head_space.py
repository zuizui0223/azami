"""Direct niche-entry contrasts within represented/weak native climatic background."""
import json,sys
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import spearmanr
from analysis.v5.part2_disjunct_head_space_modules import (
    ROOT,TRAITS,AXES,TOL,DISTANCES,BANDS,STEP,H,Q,CASE,SUBS,MODULES,STATE,LEVELS,
    SHA281,checked,core,membership,wgt,summary,band,profile,compare,summarize_partition,replay
)
from analysis.v5.part2_disjunct_novelty_distance_history import nearest,geo,wquant
OUT=ROOT/"part2_disjunct_available_climate_head_space"
SHA282="3a4e3fb10a423b989f832b78c3cc6f2557a3b0c426e3e2d0260c95aa42872250"
BACKGROUNDS=("buffer200km","full_WCVP")
ARMS=("native_all","core","exterior","exterior_represented","exterior_weak")
CONTRASTS=(("exterior_vs_core","core","exterior"),
 ("represented_vs_core","core","exterior_represented"),("weak_vs_core","core","exterior_weak"),
 ("weak_vs_represented","exterior_represented","exterior_weak"),
 ("exterior_vs_native","native_all","exterior"),("represented_vs_native","native_all","exterior_represented"),
 ("weak_vs_native","native_all","exterior_weak"))
KEY=CASE+["background"]

def intersection(lo0,m0,lo1,m1):
    lo=np.maximum(lo0,lo1);hi=np.minimum(lo0+np.asarray(m0.shape),lo1+np.asarray(m1.shape))
    if np.any(hi<=lo):return None,None
    a=tuple(slice(int(i),int(j)) for i,j in zip(lo-lo0,hi-lo0))
    b=tuple(slice(int(i),int(j)) for i,j in zip(lo-lo1,hi-lo1))
    return a,b

def partition(pc,lo,c,blo,b,old):
    i,j=intersection(blo,b,lo,c)
    exterior=b.copy()
    if i is not None:exterior[i]&=~c[j]
    bg=membership(pc,blo,b)
    er=membership(pc,blo,exterior)
    overlap=bg-er
    np.testing.assert_allclose(membership(pc,lo,c),old,atol=TOL,rtol=0)
    weak=1-old-er
    assert np.min(weak)>=-TOL and np.min(overlap)>=-TOL and np.max(overlap-old)<=TOL
    weak=np.clip(weak,0.,1.)
    np.testing.assert_allclose(old+er+weak,1.,atol=TOL,rtol=0)
    return er,weak,np.clip(old-overlap,0.,1.),bg

def self_test():
    pc=np.array([[0.,0.,0.],[1.,1.,1.],[40.,40.,40.]])
    lo=np.array([-3,-3,-3]);c=np.ones((7,7,7),bool)
    old=membership(pc,lo,c)
    er,ew,cw,bg=partition(pc,lo,c,lo,c,old)
    np.testing.assert_allclose(er,0,atol=TOL)
    np.testing.assert_allclose(ew,1-old,atol=TOL)
    np.testing.assert_allclose(cw,0,atol=TOL)
    er,ew,cw,bg=partition(pc,lo,c,lo+2,c,old)
    np.testing.assert_allclose(old+er+ew,1.,atol=TOL)
    assert np.min(er)>=0 and np.min(ew)>=0 and np.all(bg<=1+TOL)
    print("PASS exact grid partition, adjoint closure, distant point",flush=True)

def output_group(U,meta,ni,j,y,x,u,cut,wr,wt,parts,coreweak,bg,dist,prior_s,prior_t,prior_m,out):
    key=tuple(meta[k] for k in CASE)
    ps=prior_s.loc[key]
    sr=dict(**meta,core_weak_background_mass=float(wt@coreweak[j]),background_represented_mass=float(wt@bg[j]))
    for i,k in enumerate(("core","exterior")):
        m=parts[k][j];a,b=band(y[j],wt,u[j],cut,m)
        err=replay([a[k0] for k0 in ("mass","record_ess","observer_ess","supported")],
                   [ps["target_"+k+"_"+k0] for k0 in ("mass","record_ess","observer_ess","supported")])
        for t,tr in enumerate(TRAITS):
            for q,ep in enumerate(Q):
                err=max(err,replay(b[t,q],prior_t.loc[key+(tr,ep)]["target_"+k]))
        out["replay"].append(dict(**meta,arm=k,max_error=err))
    p={"native_all":profile(U,y[ni],wr,cut,normalize=False)}
    for name,part in parts.items():
        a,sm=band(y[j],wt,u[j],cut,part[j]);ww=wt*part[j]
        row=dict(**meta,arm=name,**a,**sr_without_meta(sr,meta))
        if a["supported"]:
            ww=ww/ww.sum()
            p[name]=profile(U,y[j],ww,cut,normalize=False)
            row.update(distance_mean_km=float(ww@dist),distance_median_km=wquant(dist,ww,.5))
            for q,k in enumerate(AXES):row["climate_mean_"+k]=float(ww@x[j,q])
        else:p[name]=None
        out["support"].append(row)
    native=p["native_all"]["state"]
    assert np.all(native>0)
    marg=np.ones((3,3,3))
    for k in range(3):
        f=native.sum(axis=tuple(i for i in range(3) if i!=k));sh=[1,1,1];sh[k]=3;marg*=f.reshape(sh)
    for name in ARMS:
        a=p[name]
        for t in STATE:
            out["states"].append(dict(**meta,arm=name,state="|".join(LEVELS[i] for i in t),
                 frequency=float(a["state"][t]) if a is not None else np.nan))
        if a is not None:
            z=a["state"]
            out["rarity"].append(dict(**meta,arm=name,joint=float(-(z*np.log(native)).sum()),
                marginal_sum=float(-(z*np.log(marg)).sum()),combination=float(-(z*np.log(native/marg)).sum())))
        else:out["rarity"].append(dict(**meta,arm=name,joint=np.nan,marginal_sum=np.nan,combination=np.nan))
    for contrast,an,bn in CONTRASTS:
        a,b=p[an],p[bn]
        for k,ix in enumerate(SUBS):
            row=dict(**meta,contrast=contrast,module=MODULES[k],dimensions=len(ix))
            if a is None or b is None:row["status"]="unsupported_band"
            else:row.update(compare(U,a,b,ix,k))
            if contrast in ("exterior_vs_core","exterior_vs_native"):
                q=prior_m.loc[key+(contrast,MODULES[k])]
                assert row["status"]==q.status,(meta,contrast,MODULES[k],row["status"],q.status)
                if row["status"]=="descriptive":
                    names=["TV","volume_ratio","trace_delta","centroid_distance","target_mass_in_reference_HDR","categorical_TV"]
                    error=replay([row[v] for v in names],[q[v] for v in names])
                    out["replay"].append(dict(**meta,arm=contrast+"_"+MODULES[k],max_error=error))
            out["metrics"].append(row)

def sr_without_meta(a,m):return {k:v for k,v in a.items() if k not in m}

def main():
    self_test()
    from analysis.v5 import part2_global_bio4_direction as G
    from analysis.v5 import part2_unconditioned_niche_phenotype as U
    D,A,N,T,F,R=G.D,G.A,G.N,G.T,G.F,G.R
    assert D.FLOOR==1e-4 and U.G.H==H and U.G.STEP==STEP
    with checked("pr282_reference.zip",SHA282) as z:
        assert json.load(z.open("receipt.json"))["source"]==161089
        old={k:pd.read_csv(z.open(k+".csv")) for k in ("components","coverage","support","metrics","history","distance","climate")}
    with checked("pr281_reference.zip",SHA281) as z:
        assert json.load(z.open("receipt.json"))["source"]==161089
        oldt=pd.read_csv(z.open("traits.csv")).set_index(CASE+["trait","metric"])
    ps=old["support"].set_index(CASE);pm=old["metrics"].set_index(CASE+["contrast","module"])
    assert ps.index.is_unique and pm.index.is_unique and oldt.index.is_unique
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




    out={k:[] for k in ("coverage","components","background","support","metrics","states","rarity","replay","failed")}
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
        nw=g[g.range_state.eq("native")];nw=nw[np.isfinite(geo(nw)).all(1)]
        dist=nearest(geo(nw),geo(si))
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
                        for gid,j in ig.items():
                            meta=dict(species=sp,comparison="introduced_component",distance_km=d,target_group=gid,weight=mode,hdr=hdr,background=name)
                            output_group(U,meta,ni,j,y,x,u,cut,wr,wgt(u[j],mode),parts,cw,br,dist[j-n],ps,oldt,pm,out)
        print(sp,"background partition completed",flush=True)
    assert total==161089
    for name,keys,cols in (("components",["species","distance_km","range_state","component"],["records","observers","occupied_cells"]),
                           ("coverage",["species","distance_km","range_state"],["records","all_components","supported_components","supported_records","sparse_components","sparse_records"])):
        a=pd.DataFrame(out[name]).set_index(keys)[cols].sort_index();b=old[name].set_index(keys)[cols].sort_index()
        pd.testing.assert_frame_equal(a,b,check_dtype=False)
    out={k:pd.DataFrame(v) for k,v in out.items()}
    if out["failed"].empty:out["failed"]=pd.DataFrame(columns=KEY+["status"])
    s=out["support"];k=KEY+["arm"]
    assert not s.duplicated(k).any() and len(s)==4*(208-len(out["failed"]))
    p=s.pivot(index=KEY,columns="arm",values="mass")
    np.testing.assert_allclose(p["exterior"],p["exterior_represented"]+p["exterior_weak"],atol=TOL)
    np.testing.assert_allclose(p["core"]+p["exterior"],1.,atol=TOL)
    assert len(out["metrics"])==len(p)*len(CONTRASTS)*7 and len(out["states"])==len(p)*len(ARMS)*27
    assert len(out["rarity"])==len(p)*len(ARMS)
    r=out["rarity"].dropna();np.testing.assert_allclose(r.joint,r.marginal_sum+r.combination,atol=TOL)
    out["history"]=old["history"];out["distance"]=old["distance"];out["climate"]=old["climate"]
    sizes={}
    for k,d in out.items():
        assert not set(d)&{"latitude","longitude","user_id","obs_id","cell_id","siteid"}
        d.to_csv(OUT/(k+".csv"),index=False);sizes[k]=len(d)
    (OUT/"receipt.json").write_text(json.dumps(dict(status="COMPLETE",source=total,aggregate_only=True,rows=sizes,
        PR282_SHA256=SHA282,PR281_SHA256=SHA281,background_floor=1e-4,
        max_replay_error=float(out["replay"].max_error.max()) if len(out["replay"]) else None,
        source_free_tests="PASS",age_assignment=False,physiological_niche_inference=False),indent=2)+"\n")
    print(json.dumps(sizes),flush=True)
if __name__=="__main__":
    if "--self-test" in sys.argv:self_test()
    else:main()
