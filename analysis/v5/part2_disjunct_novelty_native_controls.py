"""Direct niche entry with geographic native control and fixed exterior-mass calibration."""
import hashlib,json,sys
from pathlib import Path
from zipfile import ZipFile
import numpy as np
import pandas as pd
from analysis.v5.part2_disjunct_novelty_distance_history import (
    ROOT,AXES,TRAITS,TOL,DISTANCES,KEY,BANDS,STEP,H,Q,checked,
    membership,core,geo,nearest,wquant,summary,band,wgt,summarize_partition,self_test as original_test
)
OUT=ROOT/"part2_disjunct_novelty_native_controls"
SHA279="1a4ba752c033bf46eb8f139a2a63a58aab26e484227cfb2e39c059325672d9a8"
SHA261="9c0b2d929c5ec24ee27ce5a1a360ac006795bc410e621f33661b69afaa7e460c"
CASE=["species","comparison","distance_km","target_group","weight","hdr"]
CALIPER=.10
MIN_CONTROLS=3

def replay(a,b):
    a=np.asarray(a,float);b=np.asarray(b,float)
    np.testing.assert_allclose(a,b,atol=TOL,rtol=TOL,equal_nan=True)
    keep=np.isfinite(a)&np.isfinite(b)
    return float(np.max(np.abs(a[keep]-b[keep]))) if keep.any() else 0.

def weighted_distance(v,w,part=None):
    if part is not None:
        w=w*part
        assert w.sum()>0
        w=w/w.sum()
    else:
        np.testing.assert_allclose(w.sum(),1.,atol=TOL,rtol=0)
    return dict(min_km=float(v[w>0].min()),q10_km=wquant(v,w,.10),median_km=wquant(v,w,.5),
                q90_km=wquant(v,w,.90),mean_km=float(w@v))

def emit(meta,ref,tar,mem,x,y,u,cut,wr,wt,dists,out):
    nr=summary(y[ref],wr,cut);nt=summary(y[tar],wt,cut)
    nc,sc=band(y[ref],wr,u[ref],cut,mem[ref])
    ne,se=band(y[ref],wr,u[ref],cut,1-mem[ref])
    tc,st=band(y[tar],wt,u[tar],cut,mem[tar])
    te,et=band(y[tar],wt,u[tar],cut,1-mem[tar])
    mass=float(wt@(1-mem[tar]))
    assert abs(mass-te["mass"])<TOL
    row=dict(**meta,exterior_mass=mass,target_records=len(tar),target_observers=len(np.unique(u[tar])),
             reference_records=len(ref),reference_observers=len(np.unique(u[ref])))
    for name,stat in (("native_core",nc),("native_exterior",ne),("target_core",tc),("target_exterior",te)):
        row.update({name+"_"+k:v for k,v in stat.items()})
    out["support"].append(row)
    means0=wr@x[ref];means1=wt@x[tar]
    cm=wt*mem[tar];em=wt*(1-mem[tar])
    c=(cm@x[tar])/cm.sum() if tc["supported"] else np.full(5,np.nan)
    e=(em@x[tar])/em.sum() if te["supported"] else np.full(5,np.nan)
    for j,axis in enumerate(AXES):
        out["climate"].append(dict(**meta,axis=axis,reference_mean=means0[j],target_mean=means1[j],whole_delta=means1[j]-means0[j],
                                   core_mean=c[j],exterior_mean=e[j],exterior_minus_core=e[j]-c[j],
                                   exterior_minus_reference=e[j]-means0[j]))
    for i,tr in enumerate(TRAITS):
        for k,m in enumerate(Q):
            out["traits"].append(dict(**meta,trait=tr,metric=m,native_all=nr[i,k],target_all=nt[i,k],
                whole_delta=nt[i,k]-nr[i,k],native_core=sc[i,k],native_exterior=se[i,k],
                target_core=st[i,k],target_exterior=et[i,k],exterior_minus_core=et[i,k]-st[i,k],
                exterior_minus_native=et[i,k]-nr[i,k],core_minus_native_core=st[i,k]-sc[i,k]))
    for src,v in dists.items():
        dr=dict(**meta,native_reference=src,**weighted_distance(v,wt))
        for name,part,stat in (("core",mem[tar],tc),("exterior",1-mem[tar],te)):
            dd=weighted_distance(v,wt,part) if stat["supported"] else dict(min_km=np.nan,q10_km=np.nan,median_km=np.nan,q90_km=np.nan,mean_km=np.nan)
            dr.update({name+"_"+k:val for k,val in dd.items()})
        dr["exterior_minus_core_median_km"]=dr["exterior_median_km"]-dr["core_median_km"]
        out["distance"].append(dr)
    return nr,nt

def calibrate(support,traits):
    z=support.copy()
    z["both"]=z.target_core_supported&z.target_exterior_supported
    q=traits.merge(z[CASE+["exterior_mass","both"]],on=CASE,validate="many_to_one")
    controls=q.query('comparison=="native_leave_region_out" and both').copy()
    targets=q.query('comparison=="introduced_component"').copy()
    rows=[]
    for _,r in targets.iterrows():
        g=controls[(controls.species==r.species)&(controls.weight==r.weight)&(controls.hdr==r.hdr)&
                   (controls.trait==r.trait)&(controls.metric==r.metric)&
                   (abs(controls.exterior_mass-r.exterior_mass)<=CALIPER+1e-12)]
        g=g[np.isfinite(g.exterior_minus_core)]
        assert not g.target_group.duplicated().any()
        v=g.exterior_minus_core.to_numpy(float);ok=bool(r.both and len(v)>=MIN_CONTROLS and np.isfinite(r.exterior_minus_core))
        rows.append(dict(**{k:r[k] for k in CASE+["trait","metric","exterior_mass"]},
            target_difference=r.exterior_minus_core,matched_native_regions=len(v),
            native_exterior_mass_min=g.exterior_mass.min(),native_exterior_mass_max=g.exterior_mass.max(),
            status="descriptive_calibrated" if ok else ("target_band_unsupported" if not r.both else "insufficient_native_controls"),
            native_median=float(np.median(v)) if ok else np.nan,native_min=float(v.min()) if ok else np.nan,
            native_max=float(v.max()) if ok else np.nan,
            target_minus_native_median=float(r.exterior_minus_core-np.median(v)) if ok else np.nan))
    return pd.DataFrame(rows)

def self_test():
    original_test()
    s=[];t=[]
    for i,(comp,g,m,v) in enumerate([("introduced_component","I001",.35,.07),("native_leave_region_out","A",.26,.01),
            ("native_leave_region_out","B",.35,.02),("native_leave_region_out","C",.44,.03),("native_leave_region_out","D",.46,.99)]):
        a=dict(species="test",comparison=comp,distance_km=500 if i==0 else 0,target_group=g,weight="record",hdr=.95)
        s.append(dict(**a,exterior_mass=m,target_core_supported=True,target_exterior_supported=True))
        t.append(dict(**a,trait="angle",metric="middle",exterior_minus_core=v))
    c=calibrate(pd.DataFrame(s),pd.DataFrame(t))
    assert len(c)==1 and c.matched_native_regions.iloc[0]==3
    np.testing.assert_allclose(c.target_minus_native_median,[.05],atol=TOL)
    print("PASS fixed severity caliper, all eligible controls and no trait-based matching",flush=True)

def main():
    self_test()
    from analysis.v5 import part2_global_bio4_direction as G
    from analysis.v5 import part2_unconditioned_niche_phenotype as U
    A,N,T,F,R=G.A,G.N,G.T,G.F,G.R
    assert U.G.STEP==STEP and U.G.H==H
    with checked("pr279_reference.zip",SHA279) as z:
        assert json.load(z.open("receipt.json"))["source"]==161089
        old={k:pd.read_csv(z.open(k+".csv")) for k in ("components","coverage","novelty","traits","distance")}
    with checked("pr261_reference.zip",SHA261) as z:
        ctl=pd.read_csv(z.open("regional_vectors.csv")).query('comparison=="native_leave_region_out" and scale=="TDWG3"')
        assert len(ctl)==154
    ctl=ctl.set_index(["species","region","weight"])
    assert ctl.index.is_unique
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


    out={k:[] for k in ("coverage","components","support","traits","climate","distance","replay")}
    os=old["novelty"].set_index(KEY+["hdr"])
    ot=old["traits"].set_index(KEY+["hdr","trait","metric"])
    od=old["distance"].set_index(KEY+["native_reference"])
    total=0
    for sp,g in wild.groupby("taxon_name",sort=True):
        env,_=N._background_species_audit(auth,land.dropna(subset=list(N.VARIABLES)),sp,land)
        sn,si,_,x0,x1=T.cohort(sp,g.sort_values("obs_id",kind="stable"),env,ref_ids)
        n,m=len(sn),len(si);total+=n+m
        assert (n,m)=={"Cirsium arvense":(45875,40577),"Cirsium vulgare":(30560,44077)}[sp]
        frame=pd.concat((sn,si),ignore_index=True)
        y0,y1=F.zscale(sn[R.cols()].to_numpy(float),si[R.cols()].to_numpy(float))
        y=np.vstack((y0,y1));cut=np.quantile(y0,[.2,.8],axis=0)
        a,b,_=U.pca3(x0,x1);pc=np.vstack((a,b));x=np.vstack((x0,x1))
        _,u=np.unique(frame.user_id.astype(str),return_inverse=True)
        ni,ii=np.arange(n),np.arange(n,n+m)
        nw=g[g.range_state.eq("native")]
        nw=nw[np.isfinite(geo(nw)).all(1)]
        dists={"all_wild_native":nearest(geo(nw),geo(si)),"measured_native":nearest(geo(sn),geo(si))}
        for d in DISTANCES:
            summarize_partition(sp,d,"native",ni,frame,u,out)
            ig=summarize_partition(sp,d,"introduced",ii,frame,u,out)
            for mode in ("record","observer"):
                wr=wgt(u[ni],mode)
                for p in BANDS:
                    lo,mask,expected=core(U,pc[ni],wr,p);mem=membership(pc,lo,mask)
                    np.testing.assert_allclose(wr@mem[ni],expected,atol=TOL)
                    for gid,j in ig.items():
                        meta=dict(species=sp,comparison="introduced_component",distance_km=d,target_group=gid,weight=mode,hdr=p)
                        wt=wgt(u[j],mode)
                        emit(meta,ni,j,mem,x,y,u,cut,wr,wt,{k:v[j-n] for k,v in dists.items()},out)
                        key=(sp,d,gid,mode,p);prior=os.loc[key]
                        new=out["support"][-1]
                        fields=["exterior_mass"]+[a+"_"+b for a in ("native_core","native_exterior","target_core","target_exterior") for b in ("mass","record_ess","observer_ess","supported")]
                        err=replay([new[k] for k in fields],[prior[k] for k in fields])
                        vals=["native_all","target_all","whole_delta","native_core","native_exterior","target_core","target_exterior","exterior_minus_core","exterior_minus_native","core_minus_native_core"]
                        for rr in out["traits"][-15:]:
                            oldr=ot.loc[key+(rr["trait"],rr["metric"])]
                            err=max(err,replay([rr[v] for v in vals],[oldr[v] for v in vals]))
                        for rr in out["distance"][-2:]:
                            oldr=od.loc[key[:-1]+(rr["native_reference"],)]
                            vs=["min_km","q10_km","median_km","q90_km","mean_km"]
                            err=max(err,replay([rr[v] for v in vs],[oldr[v] for v in vs]))
                        out["replay"].append(dict(**meta,max_error=err))
        regions=ctl.loc[sp].index.get_level_values("region").unique().sort_values()
        assert len(regions)=={"Cirsium arvense":40,"Cirsium vulgare":37}[sp]
        code=frame.tdwg_level3_code.astype(str).to_numpy()
        for region in regions:
            j=ni[code[ni]==region];ref=ni[code[ni]!=region]
            native_ref=nw[nw.tdwg_level3_code.astype(str)!=region]
            ds={"all_wild_native":nearest(geo(native_ref),geo(frame.iloc[j])),"measured_native":nearest(geo(frame.iloc[ref]),geo(frame.iloc[j]))}
            for mode in ("record","observer"):
                prev=ctl.loc[(sp,region,mode)]
                assert (len(j),len(np.unique(u[j])))==(int(prev.target_records),int(prev.target_observers))
                wr=wgt(u[ref],mode);wt=wgt(u[j],mode)
                for p in BANDS:
                    lo,mask,expected=core(U,pc[ref],wr,p);mem=membership(pc,lo,mask)
                    np.testing.assert_allclose(wr@mem[ref],expected,atol=TOL)
                    meta=dict(species=sp,comparison="native_leave_region_out",distance_km=0,target_group=region,weight=mode,hdr=p)
                    nr,nt=emit(meta,ref,j,mem,x,y,u,cut,wr,wt,ds,out)
                    err=0.
                    for i,tr in enumerate(TRAITS):
                        for k,m in enumerate(Q):
                            err=max(err,replay(nr[i,k],prev["reference_"+m+"_"+tr]),replay(nt[i,k],prev["target_"+m+"_"+tr]))
                    out["replay"].append(dict(**meta,max_error=err))
        print(sp,"all isolated recipients and held-out native regions complete",flush=True)
    assert total==161089
    for name,keys,cols in (("components",["species","distance_km","range_state","component"],["records","observers","occupied_cells"]),
                           ("coverage",["species","distance_km","range_state"],["records","all_components","supported_components","supported_records","sparse_components","sparse_records"])):
        a=pd.DataFrame(out[name]).set_index(keys)[cols].sort_index();b=old[name].set_index(keys)[cols].sort_index()
        pd.testing.assert_frame_equal(a,b,check_dtype=False)
    out={k:pd.DataFrame(v) for k,v in out.items()}
    for k,more in (("support",[]),("replay",[]),("traits",["trait","metric"]),("climate",["axis"]),("distance",["native_reference"])):
        assert not out[k].duplicated(CASE+more).any()
    assert len(out["support"])==412 and len(out["replay"])==412 and len(out["traits"])==6180 and len(out["climate"])==2060 and len(out["distance"])==824
    out["calibration"]=calibrate(out["support"],out["traits"])
    assert len(out["calibration"])==1560
    assert out["replay"].max_error.max()<TOL
    sizes={}
    for k,d in out.items():
        assert not set(d)&{"latitude","longitude","user_id","obs_id","cell_id","siteid"}
        d.to_csv(OUT/(k+".csv"),index=False);sizes[k]=len(d)
    (OUT/"receipt.json").write_text(json.dumps(dict(status="COMPLETE",source=total,aggregate_only=True,rows=sizes,
        PR279_SHA256=SHA279,PR261_SHA256=SHA261,caliper=CALIPER,minimum_controls=MIN_CONTROLS,
        max_replay_error=float(out["replay"].max_error.max()),historical_age_assignment=False,
        native_control_is_not_independent_replication=True),indent=2)+"\n")
    print(json.dumps(sizes),flush=True)
if __name__=="__main__":
    if "--self-test" in sys.argv:self_test()
    else:main()
