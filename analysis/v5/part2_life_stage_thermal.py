"""Fixed life-stage thermal-context diagnostic; monthly normals, not individual exposure."""
import hashlib
import json
import sys
from pathlib import Path
from zipfile import ZipFile
import numpy as np
import pandas as pd
from scipy.stats import t as student

ROOT=Path("work/submission")
OUT=ROOT/"part2_life_stage_thermal"
KEY=["species","comparison","scale","region","continent"]
K=KEY+["weight"]
GROUP=["species","comparison","weight"]
TRAITS=["chroma","angle","outline"]
ENDPOINTS=[f"{a}_{b}" for b in TRAITS for a in
           ["delta_mean","delta_variance","delta_direction","delta_middle",
            "delta_high","delta_low","loglinear","logquadratic"]]
CHELSA=["bio12","bio1","warm_excess","cold_deficit","bio15","rsds"]
WORLD=["bio12","wc_annual","wc_warm","wc_cold","bio15","rsds"]
FEATURES=["wc_annual","wc_warm","wc_cold","photo_cold","photo_prec","photo_rad"]
MODELS={"chelsa":CHELSA,"chelsa_photo":CHELSA+["photo_cold"],
        "worldclim":WORLD,"worldclim_photo":WORLD+["photo_cold"]}
ARCHIVE="ba9137703ede595a06931c0b929f8eb08014a44f0f12519386f7e8c70a338869"
TOL=1e-9

def thermal_window(t,prec,rad,m,scale,n):
    assert t.shape==prec.shape==rad.shape and t.shape[1]==12
    assert np.isfinite(t).all() and np.isfinite(prec).all() and np.isfinite(rad).all()
    assert np.all((m>=0)&(m<12)) and scale>0 and n>1
    a=t.mean(1)
    q=sum(np.roll(t,-j,axis=1) for j in range(3))/3
    idx=(m[:,None]-np.arange(3)[None,:])%12
    def near(x):return np.take_along_axis(x,idx,axis=1).mean(1)
    p=near(prec)-prec.mean(1);r=near(rad)-rad.mean(1)
    ps=p[:n].std();rs=r[:n].std()
    assert ps>0 and rs>0
    ans=np.column_stack((a/scale,(q.max(1)-a)/scale,(a-q.min(1))/scale,
                         (a-near(t))/scale,p/ps,r/rs))
    assert np.isfinite(ans).all() and np.min(ans[:,1:3])>=-TOL
    return ans,dict(native_bio1_sd=float(scale),native_photo_prec_sd=float(ps),native_photo_rad_sd=float(rs))

def pixel_ids(frame,folder):
    import rasterio
    with rasterio.open(f"zip://{(folder/'tavg.zip').resolve()}!wc2.1_10m_tavg_01.tif") as s:
        r,c=rasterio.transform.rowcol(s.transform,frame.longitude.to_numpy(),frame.latitude.to_numpy())
        r=np.asarray(r);c=np.asarray(c)
        assert np.all((r>=0)&(r<s.height)&(c>=0)&(c<s.width))
        return r.astype(np.int64)*s.width+c

def group_features(sp,sn,si,values,bench):
    from analysis.v5 import part2_native_calibrated_redistribution as P
    frame=pd.concat([sn,si],ignore_index=True);n=len(sn);m=len(si)
    names,user=np.unique(frame.user_id.astype(str).to_numpy(),return_inverse=True)
    fold=np.array([P.S.M.fold(v) for v in names])[user]
    ni=np.arange(n);ii=np.arange(n,n+m);ng=P.U.group(ni,user,fold)
    roster=set(bench[bench.species==sp][KEY].itertuples(index=False,name=None))
    seen=set();rows=[]
    for comp,src,idx in (("introduced_vs_native",si,ii),("native_leave_region_out",sn,ni)):
        for scale,region,continent,mask in P.S.groups(src):
            key=(sp,comp,scale,str(region),str(continent))
            if key not in roster:continue
            assert key not in seen;seen.add(key)
            a=ng if comp=="introduced_vs_native" else P.U.group(ni[~mask],user,fold)
            b=P.U.group(idx[mask],user,fold)
            for mode in ("record","observer"):
                q=bench.loc[(bench.species==sp)&(bench.comparison==comp)&
                            (bench.region==str(region))&(bench.continent==str(continent))&
                            (bench.weight==mode)]
                assert len(q)==1 and len(b["ix"])==int(q.target_records.iloc[0])
                assert len(b["users"])==int(q.target_observers.iloc[0])
                u=a["weights"][mode]@values[a["ix"]]
                v=b["weights"][mode]@values[b["ix"]]
                row=dict(zip(KEY,key),weight=mode)
                for k,s,t in zip(FEATURES,u,v):
                    row[f"reference_{k}"]=s;row[f"target_{k}"]=t;row[k]=t-s
                rows.append(row)
    assert roster==seen
    return rows

def rdesign(g,pred,scope,mask):
    mask=mask.copy()
    if scope=="focal":
        mask&=(g.continent.to_numpy()==("7" if g.comparison.iloc[0]=="introduced_vs_native" else "1"))
    x=g[pred].to_numpy(float)[mask];n=len(x)
    X=np.column_stack((np.ones(n),x))
    if n<20 or n-X.shape[1]<10 or np.linalg.matrix_rank(X)<X.shape[1]:return None,mask
    return X,mask

def regional_operator(X,pred):
    A=np.linalg.pinv(X);L=A.copy();names=["intercept"]+pred
    if "photo_cold" in pred:
        winter="wc_cold" if "wc_cold" in pred else "cold_deficit"
        L=np.vstack((L,A[names.index(winter)]-A[names.index("photo_cold")]))
        names=names+["winter_minus_photo"]
    return A,L,names

def regression(g):
    out=[];omit=[]
    for key,h in g.groupby(GROUP,sort=True):
        meta=dict(zip(GROUP,key));h=h.reset_index(drop=True)
        for scope in ("all","focal"):
            for model,pred in MODELS.items():
                for ep in ENDPOINTS:
                    y=h[ep].to_numpy(float);valid=np.isfinite(y)
                    X,m=rdesign(h,pred,scope,valid)
                    if X is None:
                        out.append(dict(**meta,scope=scope,model=model,endpoint=ep,n=int(m.sum()),term="unavailable"))
                        continue
                    A,L,names=regional_operator(X,pred)
                    b=L@y[m];res=y[m]-X@(A@y[m]);lev=np.sum(X*A.T,axis=1)
                    se=np.full(len(names),np.nan)
                    if np.max(lev)<1-1e-10:se=np.sqrt((L*L)@((res/(1-lev))**2))
                    t=student.ppf(.975,int(m.sum())-X.shape[1])
                    ss=np.sum((y[m]-y[m].mean())**2)
                    for j,name in enumerate(names):
                        out.append(dict(**meta,scope=scope,model=model,endpoint=ep,n=int(m.sum()),
                            term=name,coefficient=b[j],hc3=se[j],lower=b[j]-t*se[j],upper=b[j]+t*se[j],
                            condition=float(np.linalg.cond(X)),r2=1-(res@res)/ss if ss>1e-15 else np.nan))
                    focus=[j for j,k in enumerate(names) if k in
                           ["cold_deficit","wc_cold","photo_cold","winter_minus_photo"]]
                    for kind,col in (("region","region"),("continent","continent")):
                        for val in sorted(h.loc[m,col].unique()):
                            X1,m1=rdesign(h,pred,scope,valid&(h[col]!=val).to_numpy())
                            b1=regional_operator(X1,pred)[1]@y[m1] if X1 is not None else np.full(len(names),np.nan)
                            for j in focus:
                                omit.append(dict(**meta,scope=scope,model=model,endpoint=ep,
                                    omitted_kind=kind,omitted=val,n=int(m1.sum()),term=names[j],coefficient=b1[j]))
    return pd.DataFrame(out),pd.DataFrame(omit)

def indices(a):
    return np.unique(a,return_inverse=True)[1]

def eligible_pixel(pixel,month):
    q=np.unique(np.column_stack((pixel,month)),axis=0)
    p,c=np.unique(q[:,0],return_counts=True)
    return np.isin(pixel,p[c>=2])

def residualize(a,groups,w,maxiter=1000,tol=1e-9):
    z=a.copy()
    gs=[(g,np.bincount(g,weights=w)) for g in groups]
    for i in range(maxiter):
        old=z.copy()
        for g,den in gs:
            for j in range(z.shape[1]):
                u=np.bincount(g,weights=w*z[:,j],minlength=len(den))/den
                z[:,j]-=u[g]
        if np.max(abs(old-z))<tol:
            err=max(np.max(abs(np.column_stack([np.bincount(g,weights=w*z[:,j],minlength=len(den))/den
                    for j in range(z.shape[1])]))) for g,den in gs)
            if err<10*tol:return z,i+1,float(err)
    return None,maxiter,np.nan

def cluster_sum(x,g):
    return float(np.sum(np.bincount(g,weights=x)**2))

def within_pixel(sp,frame,feat,pix,m,year,n,y,cut):
    out=[];support=[]
    uid=frame.user_id.astype(str).to_numpy()
    hemi=(frame.latitude.to_numpy(float)<0).astype(int)
    calendar=(m+6*hemi)%12
    X=feat[:,[3,4,5]]
    Y=np.column_stack((y,(y<cut[0]).astype(float),(y>cut[1]).astype(float)))
    outcomes=[f"{kind}_{tr}" for kind in ("mean","low","high") for tr in TRAITS]
    for rg,mask in (("native",np.arange(len(frame))<n),("introduced",np.arange(len(frame))>=n)):
        ix=np.flatnonzero(mask);ix=ix[eligible_pixel(pix[ix],m[ix])]
        for mode in ("record","observer"):
            for spec in ("pixel_calendar_year","pixel_calendar_year_observer"):
                meta=dict(species=sp,range_state=rg,weight=mode,spec=spec)
                p=indices(pix[ix]);u=indices(uid[ix])
                ng=len(np.unique(p));nu=len(np.unique(u))
                info=dict(**meta,original_records=int(mask.sum()),records=len(ix),pixels=ng,observers=nu)
                if len(ix)<100 or min(ng,nu)<20:
                    support.append(dict(**info,status="insufficient_support"));continue
                w=np.ones(len(ix))
                if mode=="observer":w=1/np.bincount(u)[u]
                w=w/w.mean()
                groups=[p,indices(calendar[ix]),indices(year[ix])]
                if spec.endswith("_observer"):groups.append(u)
                z,it,err=residualize(np.column_stack((X[ix],Y[ix])),groups,w)
                if z is None:
                    support.append(dict(**info,status="residualization_failed",iterations=it));continue
                x=z[:,:3];v=z[:,3:];s=x.T@(w[:,None]*x)
                if np.linalg.matrix_rank(s)!=3 or np.linalg.cond(s)>1e12:
                    support.append(dict(**info,status="rank_or_condition_gate",iterations=it,condition=float(np.linalg.cond(s))));continue
                inv=np.linalg.inv(s);b=inv@(x.T@(w[:,None]*v));e=v-x@b
                ij=np.unique(np.column_stack((p,u)),axis=0,return_inverse=True)[1]
                support.append(dict(**info,status="complete",iterations=it,residual_group_mean_error=err,
                                    condition=float(np.linalg.cond(s))))
                for k,term in enumerate(("photo_cold","photo_prec","photo_rad")):
                    for j,endpoint in enumerate(outcomes):
                        score=w*(x@inv[:,k])*e[:,j]
                        vp=cluster_sum(score,p);vo=cluster_sum(score,u);vi=cluster_sum(score,ij)
                        vc=vp+vo-vi
                        se=np.sqrt(vc) if vc>=0 else np.nan
                        out.append(dict(**meta,term=term,endpoint=endpoint,coefficient=b[k,j],
                            pixel_se=np.sqrt(vp),observer_se=np.sqrt(vo),two_way_se=se,
                            lower=b[k,j]-1.96*se,upper=b[k,j]+1.96*se,
                            two_way_variance=vc,records=len(ix),pixels=ng,observers=nu))
    return out,support

def self_test():
    rng=np.random.default_rng(61211)
    t=np.tile(np.arange(12,dtype=float),(30,1))
    z,sc=thermal_window(t,rng.normal(size=t.shape),rng.normal(size=t.shape),
                        np.zeros(30,int),2,15)
    # Coldest quarter mean=1, warmest=10, near December/November/January=7.
    np.testing.assert_allclose(z[0,:4],[2.75,2.25,2.25,-.75])
    n=100;p=np.repeat(np.arange(10),10);m=np.tile(np.arange(10),10);w=rng.uniform(.5,2,n)
    x=rng.normal(size=(n,3));y=x@np.array([1.,2.,3.])+p+m*.4
    v,it,err=residualize(np.column_stack((x,y)),[p,m],w)
    assert v is not None and err<1e-8
    np.testing.assert_allclose(np.linalg.lstsq(v[:,:3]*np.sqrt(w[:,None]),v[:,3]*np.sqrt(w),rcond=None)[0],[1,2,3],atol=1e-8)
    print("PASS circular windows, weighted within-pixel residualization, known coefficients",flush=True)

def main():
    self_test()
    from analysis.v5 import part2_signed_five_axis_regional as P
    from analysis.v5 import part2_native_calibrated_redistribution as R
    from analysis.v5 import seasonal_exposure as WC
    from analysis.v5 import part2_thermal_extremes as E
    A,N,T=R.A,R.N,R.T
    bench=E.read_bench()
    with E.check_archive("azami_pr261thermal.zip",ARCHIVE) as z:
        thermal=pd.read_csv(z.open("regional_thermal_vectors.csv"),dtype={"region":str,"continent":str})
    assert len(thermal)==402 and not thermal.duplicated(K).any()
    old=P.load(234,"regional.csv");old=old[old.weight.isin(P.WEIGHTS)].copy()
    support=P.load(234,"support.csv").set_index(KEY);scales=P.load(256,"native_scale.csv")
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
        total+=len(sn)+len(si);P.collect_species(sp,sn,si,x,t,old,support,scales,rows,seen,errors)
        parts.append((sp,sn,si))
    assert total==161089 and len(seen)==201 and len(rows)==402
    verify=P.add_endpoints(pd.DataFrame(rows))
    v=verify.merge(bench,on=K,validate="one_to_one",suffixes=("","_old"));assert len(v)==402
    err=float(max(np.nanmax(abs(v[c]-v[c+"_old"])) for c in verify if c not in K and c!="replay_error"))
    assert err<TOL
    q=bench.merge(thermal,on=K,validate="one_to_one",suffixes=("","_thermal"))
    assert len(q)==402
    err2=float(max(np.nanmax(abs(q[c]-q[c+"_thermal"])) for c in bench if c not in K and c!="replay_error"))
    assert err2<TOL
    folder=ROOT/"temp";folder.mkdir(parents=True,exist_ok=True)
    region=[];point=[];point_support=[];monthly_scales=[]
    for sp,sn,si in parts:
        frame=pd.concat([sn,si],ignore_index=True);n=len(sn)
        d=pd.to_datetime(frame.observed_on,format="mixed",errors="coerce",utc=True)
        assert d.notna().all(),("date_support",sp,int(d.notna().sum()),len(frame))
        m=d.dt.month.to_numpy(int)-1;year=d.dt.year.to_numpy(int)
        monthly=WC.normals(frame,folder)
        assert all(np.isfinite(x).all() for x in monthly.values()),("monthly_support",sp)
        sd=float(sn.chelsa_bio01.to_numpy(float).std())
        values,s=thermal_window(monthly["tavg"],monthly["prec"],monthly["srad"],m,sd,n)
        monthly_scales.append(dict(species=sp,records=len(frame),**s))
        region.extend(group_features(sp,sn,si,values,thermal))
        yn,yi=R.F.zscale(sn[R.R.cols()].to_numpy(float),si[R.R.cols()].to_numpy(float))
        cut=np.quantile(yn,[.2,.8],axis=0)
        a,b=within_pixel(sp,frame,values,pixel_ids(frame,folder),m,year,n,np.vstack((yn,yi)),cut)
        point.extend(a);point_support.extend(b)
        print(sp,"verified regional and within-pixel context complete",flush=True)
    w=thermal.merge(pd.DataFrame(region),on=K,validate="one_to_one");assert len(w)==402
    c,o=regression(w)
    OUT.mkdir(parents=True,exist_ok=False)
    tables={"regional_stage_vectors":w,"regional_regression":c,"regional_omissions":o,
            "within_pixel":pd.DataFrame(point),"within_pixel_support":pd.DataFrame(point_support),
            "monthly_scales":pd.DataFrame(monthly_scales)}
    for k,d in tables.items():
        assert not set(d)&{"obs_id","user_id","latitude","longitude","pixel_id","siteid"}
        d.to_csv(OUT/(k+".csv"),index=False)
    rec=dict(status="COMPLETE",cohort=total,groups=201,prior_vector_replay=err,
             prior_thermal_common_vector_replay=err2,source_archive_sha256=ARCHIVE,
             monthly_hashes=WC.HASHES,synthetic_checks="PASS",rows={k:len(v) for k,v in tables.items()},
             aggregate_only=True,causal_selection=False)
    (OUT/"receipt.json").write_text(json.dumps(rec,indent=2,allow_nan=False)+"\n")
    print(json.dumps(rec,indent=2),flush=True)

if __name__=="__main__":
    if "--self-test" in sys.argv:self_test()
    else:main()
