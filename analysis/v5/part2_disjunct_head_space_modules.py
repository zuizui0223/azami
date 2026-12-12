"""Whole measured capitulum trait space and fixed marginal projections during niche entry."""
import hashlib,json,sys
from itertools import combinations
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import spearmanr
from analysis.v5.part2_disjunct_novelty_native_controls import (
    ROOT,AXES,TRAITS,TOL,DISTANCES,BANDS,STEP,H,Q,CASE,
    checked,membership,core,summary,band,wgt,summarize_partition,replay
)
OUT=ROOT/"part2_disjunct_head_space_modules"
SHA281="8423f3b39e221824a28529a07b4e393101d165723b7f798e04162c11f3d983d4"
SHA275="3171e4ab5f477b0c6c309202c0da1122873432323dfb9950a15acd45b75534d3"
SHA279="1a4ba752c033bf46eb8f139a2a63a58aab26e484227cfb2e39c059325672d9a8"
SUBS=tuple(q for k in (1,2,3) for q in combinations(range(3),k))
MODULES=tuple("+".join(TRAITS[i] for i in q) for q in SUBS)
ARMS=("native_all","native_core","target_all","target_core","target_exterior")
CONTRASTS=(("exterior_vs_core","target_core","target_exterior"),
           ("whole_vs_native","native_all","target_all"),
           ("exterior_vs_native","native_all","target_exterior"),
           ("core_vs_native_core","native_core","target_core"))
STATE=tuple(np.ndindex(3,3,3))
LEVELS=("low","middle","high")
METRICS=("TV","volume_ratio","trace_delta","centroid_distance","categorical_TV")
PAIRKEY=["species","distance_km","target_group","weight"]

def density(U,y,w):
    lat=U.G.lattice(y,w)
    assert tuple(U.G.SUBS)==SUBS and len(lat)==7
    result=[]
    for lo,hi,p in lat:
        np.testing.assert_allclose(p.sum(),1,atol=TOL)
        v=np.sort(p.ravel())[::-1]; cut=v[np.searchsorted(np.cumsum(v),.95)]
        m=p>=cut;n=int(m.sum());mass=float(p[m].sum())
        assert n>0 and cut>0 and .95-TOL<=mass<=1+TOL
        result.append((lo,hi,p,m,n,mass))
    return result

def profile(U,y,w,cut,normalize=True):
    if normalize:w=w/w.sum()
    else:np.testing.assert_allclose(w.sum(),1.,atol=TOL,rtol=0)
    mu=w@y;z=y-mu;cov=z.T@(w[:,None]*z)
    np.testing.assert_allclose(np.diag(cov),summary(y,w,cut)[:,1],atol=TOL)
    assert np.linalg.eigvalsh(cov).min()>=-TOL
    cat=np.where(y<cut[0],0,np.where(y>cut[1],2,1))
    st=np.bincount(np.ravel_multi_index(cat.T,(3,3,3)),weights=w,minlength=27).reshape(3,3,3)
    np.testing.assert_allclose(st.sum(),1,atol=TOL)
    for i in range(3):
        marg=st.sum(axis=tuple(j for j in range(3) if j!=i))
        np.testing.assert_allclose(marg,summary(y,w,cut)[i,2:],atol=TOL)
    try:
        d=density(U,y,w); status="descriptive"
    except ValueError as e:
        if "lattice memory gate" not in str(e):raise
        d=None;status="lattice_memory_gate"
    return dict(mu=mu,cov=cov,state=st,density=d,status=status)

def project_cat(p,ix):
    return p.sum(axis=tuple(i for i in range(3) if i not in ix))

def compare(U,a,b,ix,j):
    va,vb=a["cov"][np.ix_(ix,ix)],b["cov"][np.ix_(ix,ix)]
    ta,tb=np.trace(va),np.trace(vb)
    ma,mb=a["mu"][list(ix)],b["mu"][list(ix)]
    ca,cb=project_cat(a["state"],ix),project_cat(b["state"],ix)
    row=dict(trace_reference=ta,trace_target=tb,trace_delta=tb-ta,
             trace_ratio=tb/ta if ta>0 else np.nan,
             centroid_distance=float(np.linalg.norm(mb-ma)),
             categorical_TV=float(.5*np.abs(ca-cb).sum()),
             covariance_det_reference=float(np.linalg.det(va)),
             covariance_det_target=float(np.linalg.det(vb)),
             covariance_frobenius_change=float(np.linalg.norm(vb-va)),
             eigen_min_reference=float(np.linalg.eigvalsh(va).min()),
             eigen_min_target=float(np.linalg.eigvalsh(vb).min()),
             eigen_max_reference=float(np.linalg.eigvalsh(va).max()),
             eigen_max_target=float(np.linalg.eigvalsh(vb).max()))
    for i,m in enumerate(TRAITS):
        row["delta_mean_"+m]=float(b["mu"][i]-a["mu"][i]) if i in ix else np.nan
    if a["density"] is None or b["density"] is None:
        row["status"]="lattice_memory_gate"
    else:
        row.update(U.geometry(a["density"][j],b["density"][j]));row["status"]="descriptive"
    return row

def emit(U,meta,ref,tar,mem,y,u,cut,wr,wt,old_s,old_t,old_o,out):
    key=tuple(meta[k] for k in CASE)
    prior=old_s.loc[key]
    nr=summary(y[ref],wr,cut);nt=summary(y[tar],wt,cut)
    nc,sc=band(y[ref],wr,u[ref],cut,mem[ref])
    ne,se=band(y[ref],wr,u[ref],cut,1-mem[ref])
    tc,st=band(y[tar],wt,u[tar],cut,mem[tar])
    te,et=band(y[tar],wt,u[tar],cut,1-mem[tar])
    sr=dict(**meta,exterior_mass=float(wt@(1-mem[tar])),
            reference_records=len(ref),target_records=len(tar),
            reference_observers=len(np.unique(u[ref])),target_observers=len(np.unique(u[tar])))
    for name,stat in (("native_core",nc),("native_exterior",ne),("target_core",tc),("target_exterior",te)):
        sr.update({name+"_"+k:v for k,v in stat.items()})
    fields=["exterior_mass","reference_records","target_records","reference_observers","target_observers"]+[a+"_"+b for a in ("native_core","native_exterior","target_core","target_exterior") for b in ("mass","record_ess","observer_ess","supported")]
    err=replay([sr[k] for k in fields],[prior[k] for k in fields])
    for i,t in enumerate(TRAITS):
        for j,m in enumerate(Q):
            q=old_t.loc[key+(t,m)]
            vals=[nr[i,j],nt[i,j],sc[i,j],se[i,j],st[i,j],et[i,j]]
            err=max(err,replay(vals,[q[k] for k in ("native_all","target_all","native_core","native_exterior","target_core","target_exterior")]))
    out["support"].append(sr)
    arms={"native_all":(ref,wr,True),"native_core":(ref,wr*mem[ref],nc["supported"]),
          "target_all":(tar,wt,True),"target_core":(tar,wt*mem[tar],tc["supported"]),
          "target_exterior":(tar,wt*(1-mem[tar]),te["supported"])}
    p={}
    for name,(ix,w,ok) in arms.items():
        a=profile(U,y[ix],w,cut,normalize=name not in ("native_all","target_all")) if ok else None;p[name]=a
        for i in range(3):
            for j in range(i,3):
                cov=a["cov"] if a is not None else np.full((3,3),np.nan)
                den=np.sqrt(cov[i,i]*cov[j,j])
                out["covariance"].append(dict(**meta,arm=name,trait1=TRAITS[i],trait2=TRAITS[j],
                    covariance=float(cov[i,j]),correlation=float(cov[i,j]/den) if den>0 else np.nan,
                    status="descriptive" if ok else "unsupported_band"))
        for state in STATE:
            out["states"].append(dict(**meta,arm=name,state="|".join(LEVELS[i] for i in state),
                frequency=float(a["state"][state]) if ok else np.nan,status="descriptive" if ok else "unsupported_band"))
    for contrast,refname,tarname in CONTRASTS:
        a,b=p[refname],p[tarname];rows=[]
        for j,ix in enumerate(SUBS):
            row=dict(**meta,contrast=contrast,module=MODULES[j],dimensions=len(ix))
            if a is None or b is None:row["status"]="unsupported_band"
            else:row.update(compare(U,a,b,ix,j))
            rows.append(row);out["metrics"].append(row)
        if a is not None and b is not None:
            joint=rows[-1]["categorical_TV"]
            assert all(q["categorical_TV"]<=joint+TOL for q in rows[:-1])
            if all(q["status"]=="descriptive" for q in rows):
                assert all(q["TV"]<=rows[-1]["TV"]+TOL for q in rows[:-1])
            if contrast=="whole_vs_native" and meta["comparison"]=="introduced_component":
                k=tuple(meta[k] for k in PAIRKEY);q=old_o.loc[k]
                assert rows[-1]["status"]==q.status
                if q.status=="descriptive":
                    names=["overlap","TV","volume_ratio","target_mass_in_reference_HDR","target_shared_volume","reference_shared_volume"]
                    err=max(err,replay([rows[-1][k] for k in names],[q[k] for k in names]))
    out["replay"].append(dict(**meta,max_error=err))

def calibrate(support,metrics):
    q=metrics.query('contrast=="exterior_vs_core"').merge(support[CASE+["exterior_mass"]],on=CASE,validate="many_to_one")
    c=q.query('comparison=="native_leave_region_out"')
    t=q.query('comparison=="introduced_component"')
    out=[]
    for k,g in t.groupby(["species","weight","hdr","module"]):
        h=c[(c.species==k[0])&(c.weight==k[1])&(c.hdr==k[2])&(c.module==k[3])]
        for _,r in g.iterrows():
            z=h[abs(h.exterior_mass-r.exterior_mass)<=.10+1e-12]
            for ep in METRICS:
                v=z[ep].dropna();ok=len(v)>=3 and pd.notna(r[ep])
                out.append(dict(**{a:r[a] for a in CASE+["module","exterior_mass"]},endpoint=ep,
                    target=r[ep],n_controls=len(v),status="descriptive_calibrated" if ok else "unsupported",
                    native_median=float(v.median()) if ok else np.nan,
                    native_min=float(v.min()) if ok else np.nan,native_max=float(v.max()) if ok else np.nan,
                    delta_to_median=float(r[ep]-v.median()) if ok else np.nan))
    return pd.DataFrame(out)

def correspondence(s,m,d,c):
    q=m.query('contrast=="exterior_vs_core" and comparison=="introduced_component"')
    q=q.merge(s[CASE+["exterior_mass"]],on=CASE,validate="many_to_one")
    q=q.merge(d.query('native_reference=="all_wild_native"')[CASE+["median_km","exterior_minus_core_median_km"]],on=CASE,validate="many_to_one")
    cc=c.pivot(index=CASE,columns="axis",values="exterior_minus_core").reset_index()
    q=q.merge(cc,on=CASE,validate="many_to_one");out=[]
    group=["species","distance_km","weight","hdr","module"]
    for k,g in q.groupby(group):
        for pred in ("exterior_mass","median_km","exterior_minus_core_median_km")+tuple(AXES):
            for ep in METRICS:
                v=g[[pred,ep]].dropna()
                rho=spearmanr(v[pred],v[ep]).statistic if len(v)>=3 and v[pred].nunique()>1 and v[ep].nunique()>1 else np.nan
                out.append(dict(zip(group,k),predictor=pred,endpoint=ep,n=len(v),rho=rho))
    return pd.DataFrame(out)

def self_test():
    from analysis.v5 import part2_unconditioned_niche_phenotype as U
    rng=np.random.default_rng(20261212)
    y=rng.normal(size=(400,3));w=np.ones(len(y))/len(y);cut=np.quantile(y,[.2,.8],axis=0)
    a=profile(U,y,w,cut);b=profile(U,y,w,cut)
    for j,ix in enumerate(SUBS):
        r=compare(U,a,b,ix,j)
        np.testing.assert_allclose([r["TV"],r["trace_delta"],r["centroid_distance"],r["categorical_TV"]],0,atol=TOL)
    # Same marginal distributions, opposite trait association: joint changes while margins do not.
    x=np.linspace(-2,2,200);p=np.column_stack([x,x,x]);q=np.column_stack([x,-x,x])
    w=np.ones(len(x))/len(x);cut=np.quantile(p,[.2,.8],axis=0)
    a=profile(U,p,w,cut);b=profile(U,q,w,cut)
    for j in range(3):assert compare(U,a,b,SUBS[j],j)["TV"]<TOL
    assert compare(U,a,b,SUBS[-1],6)["TV"]>.1
    np.testing.assert_allclose(U.geometry(U.hdr(y,np.ones(len(y))/len(y)),a["density"][-1])["overlap"],U.geometry(U.hdr(y,np.ones(len(y))/len(y)),U.hdr(p,w))["overlap"],atol=TOL)
    print("PASS identical distributions, projected density and joint dependence contrast",flush=True)

def main():
    self_test()
    from analysis.v5 import part2_global_bio4_direction as G
    from analysis.v5 import part2_unconditioned_niche_phenotype as U
    A,N,T,F,R=G.A,G.N,G.T,G.F,G.R
    assert U.G.STEP==STEP and U.G.H==H
    with checked("pr281_reference.zip",SHA281) as z:
        assert json.load(z.open("receipt.json"))["source"]==161089
        old={k:pd.read_csv(z.open(k+".csv")) for k in ("components","coverage","support","traits","climate","distance")}
    with checked("pr275_reference.zip",SHA275) as z:
        oo=pd.read_csv(z.open("overlap.csv")).query('comparison=="introduced_vs_full_native" and space=="trait3" and weight in ["record","observer"]').rename(columns={"target_component":"target_group"}).set_index(PAIRKEY)
        assert len(oo)==52 and oo.index.is_unique
    with checked("pr279_reference.zip",SHA279) as z:
        history=pd.read_csv(z.open("history.csv"))
    old_s=old["support"].set_index(CASE);old_t=old["traits"].set_index(CASE+["trait","metric"])
    assert len(old_s)==412 and old_s.index.is_unique and len(old_t)==6180 and old_t.index.is_unique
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



    out={k:[] for k in ("coverage","components","support","metrics","covariance","states","replay")}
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
        for d in DISTANCES:
            summarize_partition(sp,d,"native",ni,frame,u,out)
            ig=summarize_partition(sp,d,"introduced",ii,frame,u,out)
            for mode in ("record","observer"):
                wr=wgt(u[ni],mode)
                for hdr in BANDS:
                    lo,mask,expected=core(U,pc[ni],wr,hdr);mem=membership(pc,lo,mask)
                    np.testing.assert_allclose(wr@mem[ni],expected,atol=TOL)
                    for gid,j in ig.items():
                        meta=dict(species=sp,comparison="introduced_component",distance_km=d,target_group=gid,weight=mode,hdr=hdr)
                        emit(U,meta,ni,j,mem,y,u,cut,wr,wgt(u[j],mode),old_s,old_t,oo,out)
        regions=old["support"].query('species==@sp and comparison=="native_leave_region_out"').target_group.unique()
        assert len(regions)=={"Cirsium arvense":40,"Cirsium vulgare":37}[sp]
        code=frame.tdwg_level3_code.astype(str).to_numpy()
        for region in sorted(regions):
            j=ni[code[ni]==region];ref=ni[code[ni]!=region]
            for mode in ("record","observer"):
                wr=wgt(u[ref],mode);wt=wgt(u[j],mode)
                for hdr in BANDS:
                    lo,mask,expected=core(U,pc[ref],wr,hdr);mem=membership(pc,lo,mask)
                    np.testing.assert_allclose(wr@mem[ref],expected,atol=TOL)
                    meta=dict(species=sp,comparison="native_leave_region_out",distance_km=0,target_group=region,weight=mode,hdr=hdr)
                    emit(U,meta,ref,j,mem,y,u,cut,wr,wt,old_s,old_t,oo,out)
        print(sp,"whole and projected head spaces complete",flush=True)
    assert total==161089
    for name,keys,cols in (("components",["species","distance_km","range_state","component"],["records","observers","occupied_cells"]),
                           ("coverage",["species","distance_km","range_state"],["records","all_components","supported_components","supported_records","sparse_components","sparse_records"])):
        a=pd.DataFrame(out[name]).set_index(keys)[cols].sort_index();b=old[name].set_index(keys)[cols].sort_index()
        pd.testing.assert_frame_equal(a,b,check_dtype=False)
    out={k:pd.DataFrame(v) for k,v in out.items()}
    assert len(out["support"])==412 and len(out["replay"])==412
    assert len(out["metrics"])==412*4*7 and len(out["covariance"])==412*5*6 and len(out["states"])==412*5*27
    assert not out["metrics"].duplicated(CASE+["contrast","module"]).any()
    assert set(map(tuple,out["support"][CASE].to_numpy()))==set(old_s.index)
    out["calibration"]=calibrate(out["support"],out["metrics"])
    assert len(out["calibration"])==104*7*len(METRICS)
    out["rank"]=correspondence(out["support"],out["metrics"],old["distance"],old["climate"])
    out["history"]=history
    out["distance"]=old["distance"];out["climate"]=old["climate"]
    assert out["replay"].max_error.max()<TOL
    sizes={}
    for k,d in out.items():
        assert not set(d)&{"latitude","longitude","user_id","obs_id","cell_id","siteid"}
        d.to_csv(OUT/(k+".csv"),index=False);sizes[k]=len(d)
    (OUT/"receipt.json").write_text(json.dumps(dict(status="COMPLETE",source=total,aggregate_only=True,rows=sizes,
        PR281_SHA256=SHA281,PR275_SHA256=SHA275,PR279_SHA256=SHA279,max_replay_error=float(out["replay"].max_error.max()),
        climate_HDR=[.95,.99],phenotype_HDR=.95,bandwidth=H,step=STEP,
        source_free_tests="PASS",native_caliper=.10,minimum_controls=3,no_age_assignment=True),indent=2)+"\n")
    print(json.dumps(sizes),flush=True)
if __name__=="__main__":
    if "--self-test" in sys.argv:self_test()
    else:main()
