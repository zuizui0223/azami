"""Fixed temperature-by-radiation follow-up, original S2 source and aggregate-only output."""
import hashlib
import json
import sys
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import t as student
from analysis.v5 import part2_life_stage_thermal_sparse as S
from analysis.v5 import part2_interannual_thermal as M
from analysis.v5 import part2_thermal_extremes as E

ROOT=Path("work/submission")
OUT=ROOT/"part2_temperature_radiation"
TRAITS=["chroma","angle","outline"]
AXES=["bio05","rsds","bio18","elevation","bio12","bio1","bio4","bio15"]
EXTRA={
 "chelsa_bio05":"90078d99eeb0b08dd1a115a5ffa60b7c19e5849686854db950283cbac9d3817d",
 "chelsa_bio18":"68b0b1cb905cdf6972364e947e137f714a68d287f38863b1516161a2a4bbd7ec",
 "topo_elevation":"8b9ac1eddbb1e51ea4aa860f637a5ec30096e1668a85303febe0d91abf901017"}
MODELS={
 "legacy_linear":["bio05","rsds","bio18","elevation","temp_rad"],
 "current_quadratic":["bio05","rsds","bio12","bio1","bio4","bio15","temp_sq","rad_sq","temp_rad"]}
KEY=E.K
TOL=1e-9

def sample_extra(frame):
    import requests
    from analysis.v4 import s1_s2_extreme_environment as V
    with E.check_archive("azami_pr146.zip",E.THERMAL) as z:
        r=json.loads(z.read("environment_source_receipt.json"))
    assert r["status"]=="ALL_REQUESTED_REAL_RASTERS_SAMPLED"
    source={x["variable"]:x for x in r["sources"]}
    folder=ROOT/"temp";folder.mkdir(parents=True,exist_ok=True)
    values=[];receipts=[]
    for name,sha in EXTRA.items():
        meta=source[name];assert meta["download_sha256"]==sha
        path=folder/(name+("_functional.zip" if name=="topo_elevation" else "_functional.tif"))
        if not path.exists():
            part=path.with_suffix(".part");part.unlink(missing_ok=True)
            with requests.get(meta["url"],stream=True,timeout=(25,150),
                              headers={"User-Agent":"azami-functional-radiation-20261211"}) as resp:
                resp.raise_for_status();n=0
                with part.open("wb") as f:
                    for chunk in resp.iter_content(chunk_size=1024*1024):
                        n+=len(chunk);assert n<=V.MAX_BYTES;f.write(chunk)
                assert n==meta["download_bytes"]
            part.replace(path)
        assert V.sha256(path)==sha
        raster=V.open_raster(path,name,folder)
        v,rec=V.sample_grid(raster,name,frame)
        for k in ("width","height","crs","scale","offset","source_dtype","variable_unit"):
            assert rec[k]==meta[k],(name,k,rec[k],meta[k])
        values.append(v);receipts.append(dict(**rec,source_sha256=sha,url=meta["url"]))
        print("Verified raster",name,rec["n_finite_extracted"],flush=True)
    return np.column_stack(values),receipts

def groups(frame):
    from analysis.v5.run import blocks
    d=pd.to_datetime(frame.observed_on,format="mixed",errors="coerce",utc=True)
    assert d.notna().all()
    return (np.asarray(blocks(frame,5),int),np.asarray(blocks(frame,20),int),
            d.dt.year.to_numpy(int)*12+d.dt.month.to_numpy(int)-1,
            M.indices(frame.user_id.astype(str).to_numpy()))

def fit(x,y,site,calendar,user,w,observer):
    g=[M.indices(site),M.indices(calendar)]
    if observer:g.append(M.indices(user))
    while len(g)<4:g.append(np.zeros(len(w),int))
    before=len(S.DIAG)
    z,it,err=S.sparse_projection(np.column_stack((x,y)),g,w)
    assert len(S.DIAG)==before+1
    info=dict(S.DIAG[-1])
    if z is None:return None,dict(**info,fit_status="projection_failed")
    p=x.shape[1];a=z[:,:p];v=z[:,p:];cross=a.T@(w[:,None]*a)
    cond=float(np.linalg.cond(cross));rank=int(np.linalg.matrix_rank(cross))
    info.update(rank=rank,condition=cond)
    if rank<p or not np.isfinite(cond) or cond>1e12:
        return None,dict(**info,fit_status="rank_or_condition_gate")
    inv=np.linalg.inv(cross);b=inv@(a.T@(w[:,None]*v));e=v-a@b
    score=w[:,None,None]*(a@inv)[:,:,None]*e[:,None,:]
    np.testing.assert_allclose(a.T@(w[:,None]*e),0,atol=1e-6,rtol=0)
    return (b,score),dict(**info,fit_status="complete")

def operators(names,q):
    n=len(names);C=np.eye(n);keys=list(names)
    low=np.zeros(n);high=np.zeros(n)
    for v,temp in [(low,q[0]),(high,q[1])]:
        v[names.index("rsds")]=1
        v[names.index("temp_rad")]=temp
        if "rad_sq" in names:v[names.index("rad_sq")]=2*q[2]
    C=np.vstack((C,low,high,high-low))
    keys+=["rad_at_low_temp","rad_at_high_temp","rad_high_minus_low"]
    return keys,C

def interval(beta,var,df):
    se=np.sqrt(np.where(var>0,var,np.nan))
    if df<7:se[:]=np.nan
    q=student.ppf(.975,df) if df>0 else np.nan
    p=2*student.sf(np.abs(beta/se),df) if df>0 else np.full_like(beta,np.nan)
    return se,beta-q*se,beta+q*se,p

def emit(meta,term,b,s,block,user,supported):
    nb=len(np.unique(block));nu=len(np.unique(user))
    vb=M.cluster(s,block);vu=M.cluster(s,user);_,vt=M.twoway(s,block,user)
    intervals={"block":interval(b,vb,nb-1),"observer":interval(b,vu,nu-1),
               "two_way":interval(b,vt,min(nb,nu)-1)}
    rows=[]
    for j,trait in enumerate(TRAITS):
        row=dict(**meta,term=term,trait=trait,coefficient=float(b[j]),
                 local_support=bool(supported),clusters=nb,observers=nu,
                 block_variance=vb[j],observer_variance=vu[j],two_way_variance=vt[j])
        for k,(se,lo,hi,p) in intervals.items():
            row.update({k+"_se":se[j],k+"_lower":lo[j],k+"_upper":hi[j],k+"_p":p[j]})
        rows.append(row)
    return rows

def support_at(frame,z,mask,site,block,user,q):
    rows=[]
    for label,t in (("low",q[0]),("high",q[1])):
        sel=mask&(abs(z[:,0]-t)<=.5)&(abs(z[:,1]-q[2])<=.5)
        a=dict(point=label,records=int(sel.sum()),sites=len(np.unique(site[sel])),
               blocks=len(np.unique(block[sel])),observers=len(np.unique(user[sel])),
               temp_z=t,rad_z=q[2])
        a["supported"]=a["records"]>=100 and a["observers"]>=20 and a["blocks"]>=3
        rows.append(a)
    return rows

def add_holm(d,m):
    if not len(d):return d
    d=d.copy();d["interaction_holm"]=np.nan
    for _,g in d[d.term=="temp_rad"].groupby(["model","weight","observer_FE"]):
        j=g["two_way_p"].dropna().sort_values()
        assert len(j)<=m
        d.loc[j.index,"interaction_holm"]=np.minimum(1,np.maximum.accumulate(j.to_numpy()*(m-np.arange(len(j)))))
    return d

def analyse(sp,frame,n,y,extra):
    site,block,calendar,user=groups(frame)
    raw=np.column_stack((extra[:,0],frame.chelsa_rsds_mean.to_numpy(float),extra[:,1:3],
                         frame[["chelsa_bio12","chelsa_bio01","chelsa_bio04","chelsa_bio15"]].to_numpy(float)))
    assert raw.shape==(len(frame),8)
    native=np.arange(len(frame))<n;ok=np.isfinite(raw).all(1)
    ns=raw[native&ok]
    assert len(ns)>=100
    mu=ns.mean(0);sd=ns.std(0);assert np.all(sd>0)
    z=(raw-mu)/sd
    q=np.array([np.quantile(z[native&ok,0],.2),np.quantile(z[native&ok,0],.8),
                np.quantile(z[native&ok,1],.5)])
    assert q[0]<q[1]
    data={k:z[:,j] for j,k in enumerate(AXES)}
    data.update(temp_sq=z[:,0]**2,rad_sq=z[:,1]**2,temp_rad=z[:,0]*z[:,1])
    coverage=[];local=[];coeff=[];direct=[];fits=[];support={}
    for rg,arm in [("native",native),("introduced",~native)]:
        mask=arm&ok
        coverage.append(dict(species=sp,range_state=rg,original=int(arm.sum()),complete=int(mask.sum()),
                             **{k+"_finite":int((arm&np.isfinite(raw[:,j])).sum()) for j,k in enumerate(AXES)}))
        rr=support_at(frame,z,mask,site,block,user,q)
        for row in rr:local.append(dict(species=sp,range_state=rg,**row))
        support[rg]={v["point"]:v["supported"] for v in rr}
    def is_supported(term,rg):
        if term=="rad_at_low_temp":return support[rg]["low"]
        if term=="rad_at_high_temp":return support[rg]["high"]
        if term=="rad_high_minus_low":return all(support[rg].values())
        return True
    for model,names in MODELS.items():
        keys,C=operators(names,q);X=np.column_stack([data[k] for k in names])
        for weight in ("record","observer"):
            for obs in (False,True):
                arms={}
                for rg,arm in [("native",native),("introduced",~native)]:
                    ix=np.flatnonzero(arm&ok);bl=block[ix];uu=user[ix]
                    base=dict(species=sp,range_state=rg,model=model,weight=weight,observer_FE=obs,
                              records=len(ix))
                    if len(ix)<100 or len(np.unique(bl))<8 or len(np.unique(uu))<20:
                        fits.append(dict(**base,fit_status="insufficient_support"));continue
                    w=np.ones(len(ix))
                    if weight=="observer":w=1/np.bincount(M.indices(uu))[M.indices(uu)]
                    w/=w.mean()
                    f,d=fit(X[ix],y[ix],site[ix],calendar[ix],uu,w,obs)
                    d.pop("records",None);fits.append(dict(**base,**d))
                    if f is None:continue
                    b,score=f;bc=C@b;sc=np.einsum("kp,npt->nkt",C,score)
                    np.testing.assert_allclose(bc[-1],b[names.index("temp_rad")]*(q[1]-q[0]),atol=TOL)
                    np.testing.assert_allclose(sc[:,-1],score[:,names.index("temp_rad")]*(q[1]-q[0]),atol=TOL)
                    for j,term in enumerate(keys):
                        coeff.extend(emit(base,term,bc[j],sc[:,j,:],bl,uu,is_supported(term,rg)))
                    arms[rg]=(bc,sc,bl,uu,len(ix))
                if len(arms)==2:
                    a=arms["native"];b=arms["introduced"]
                    meta=dict(species=sp,range_state="introduced_minus_native",model=model,weight=weight,
                              observer_FE=obs,native_records=a[4],introduced_records=b[4])
                    for j,term in enumerate(keys):
                        direct.extend(emit(meta,term,b[0][j]-a[0][j],np.vstack((-a[1][:,j,:],b[1][:,j,:])),
                                           np.r_[a[2],b[2]],np.r_[a[3],b[3]],
                                           is_supported(term,"native") and is_supported(term,"introduced")))
    scale=[dict(species=sp,axis=k,native_mean=mu[j],native_sd=sd[j]) for j,k in enumerate(AXES)]
    scale.extend(dict(species=sp,axis=k,native_mean=float(v),native_sd=np.nan) for k,v in
                 [("temp_q20_z",q[0]),("temp_q80_z",q[1]),("rad_median_z",q[2])])
    return coeff,direct,fits,coverage,local,scale

def self_test():
    S.self_test()
    # Regression test for the real archived elevation source's container format.
    from tempfile import TemporaryDirectory
    from zipfile import ZipFile
    from analysis.v4 import s1_s2_extreme_environment as V
    with TemporaryDirectory() as td:
        folder=Path(td);archive=folder/"elevation.zip"
        payload=b"elevation decoder fixture"
        with ZipFile(archive,"w") as z:z.writestr("wc2.1_30s_elev.tif",payload)
        raster=V.open_raster(archive,"topo_elevation",folder)
        assert raster.read_bytes()==payload
        assert V.open_raster(raster,"chelsa_bio05",folder)==raster
    rng=np.random.default_rng(61211)
    n=600;g=rng.integers(0,15,n);u=rng.integers(0,60,n);t=rng.integers(0,24,n)
    z=rng.normal(size=(n,8));v=dict(zip(AXES,z.T))
    v.update(temp_sq=z[:,0]**2,rad_sq=z[:,1]**2,temp_rad=z[:,0]*z[:,1])
    for names in MODELS.values():
        x=np.column_stack([v[k] for k in names]);b=rng.normal(size=(len(names),3))
        y=x@b+rng.normal(size=(15,3))[g]+rng.normal(size=(60,3))[u]+rng.normal(size=(24,3))[t]
        f,d=fit(x,y,g,t,u,rng.uniform(.3,2,n),True)
        assert f is not None
        np.testing.assert_allclose(f[0],b,atol=1e-8)
        keys,C=operators(names,[-.7,.9,.2])
        np.testing.assert_allclose((C@f[0])[-1],1.6*b[names.index("temp_rad")],atol=1e-8)
    S.DIAG.clear()
    print("PASS sparse projection and known temperature-by-radiation derivatives",flush=True)

def main():
    self_test()
    from analysis.v5 import part2_signed_five_axis_regional as P
    from analysis.v5 import part2_native_calibrated_redistribution as R
    A,N,T=R.A,R.N,R.T
    bench=E.read_bench();old=P.load(234,"regional.csv");old=old[old.weight.isin(P.WEIGHTS)].copy()
    support=P.load(234,"support.csv").set_index(E.KEY)
    scales=P.load(256,"native_scale.csv")
    auth=A.authority_source((A.ROOT/"private/authority350.zip").read_bytes())
    wild=pd.read_csv(A.ROOT/"private/focal_wild.csv.gz",dtype={"obs_id":str,"user_id":str},low_memory=False)
    assert len(wild)==297622 and wild.obs_id.is_unique and wild.user_id.notna().all()
    wild["_cell"]=A.angular_cells(wild.latitude,wild.longitude)
    ref_ids=wild.sort_values("obs_id").drop_duplicates(["taxon_name","range_state","_cell","user_id"]).obs_id
    assert len(ref_ids)==144178
    land=A.background_mesh(auth)
    wild,land,_=A.apply_original_five_CHELSA(wild,land,source_meta=Path("analysis/v4/environment_source_metadata.json"),work=A.ROOT/"private/rasters")
    measured=A.load_three_axis(A.ROOT/"private/original-measured.csv.gz")
    wild=wild.drop(columns=[k for k in measured if k!="obs_id"],errors="ignore").merge(measured,on="obs_id",how="left",validate="one_to_one")
    rows=[];seen=set();errors=[];total=0;parts=[]
    for sp,g in wild.groupby("taxon_name",sort=True):
        env,_=N._background_species_audit(auth,land.dropna(subset=list(N.VARIABLES)),sp,land)
        sn,si,_,x,t=T.cohort(sp,g.sort_values("obs_id",kind="stable"),env,ref_ids)
        total+=len(sn)+len(si)
        P.collect_species(sp,sn,si,x,t,old,support,scales,rows,seen,errors)
        parts.append((sp,sn,si))
    assert total==161089 and len(seen)==201 and len(rows)==402
    verify=P.add_endpoints(pd.DataFrame(rows));assert not verify.duplicated(KEY).any()
    v=verify.merge(bench,on=KEY,validate="one_to_one",suffixes=("","_old"));assert len(v)==402
    err=float(max(np.nanmax(abs(v[c]-v[c+"_old"])) for c in verify if c not in KEY and c!="replay_error"))
    assert err<TOL
    frame=pd.concat([pd.concat([sn,si],ignore_index=True) for _,sn,si in parts],ignore_index=True)
    extra,source=sample_extra(frame)
    outputs=[[] for _ in range(6)];offset=0
    for sp,sn,si in parts:
        f=pd.concat([sn,si],ignore_index=True);n=len(sn)
        yn,yi=R.F.zscale(sn[R.R.cols()].to_numpy(float),si[R.R.cols()].to_numpy(float))
        assert tuple(P.TRAITS)==tuple(TRAITS)
        a=analyse(sp,f,n,np.vstack((yn,yi)),extra[offset:offset+len(f)])
        offset+=len(f)
        for target,result in zip(outputs,a):target.extend(result)
        print("FUNCTIONAL FITS COMPLETE",sp,flush=True)
    assert offset==161089
    OUT.mkdir(parents=True,exist_ok=False)
    tabs=dict(zip(["coefficients","range_differences","fit_support","coverage","local_support","scales"],
                  [pd.DataFrame(x) for x in outputs]))
    tabs["coefficients"]=add_holm(tabs["coefficients"],12)
    tabs["range_differences"]=add_holm(tabs["range_differences"],6)
    for k,d in tabs.items():
        assert not set(d)&{"obs_id","user_id","latitude","longitude","pixel_id","observed_on"}
        d.to_csv(OUT/(k+".csv"),index=False)
    result=dict(status="COMPLETE",source_cohort=total,regional_replay=err,source_receipts=source,
                rows={k:len(v) for k,v in tabs.items()},synthetic_checks="PASS",
                aggregate_only=True,causal_selection=False,observer_FE_primary=True)
    (OUT/"receipt.json").write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")
    print(json.dumps(result,indent=2),flush=True)

if __name__=="__main__":
    if "--self-test" in sys.argv:self_test()
    else:main()
