"""Targeted warm/cold departure diagnostic, identical PR261 regional sample."""
import hashlib
import json
import sys
from pathlib import Path
from zipfile import ZipFile
import numpy as np
import pandas as pd
from scipy.stats import t as student

ROOT=Path("work/submission")
OUT=ROOT/"part2_thermal_extremes"
KEY=["species","comparison","scale","region","continent"]
K=KEY+["weight"]
GROUP=["species","comparison","weight"]
PRED=["bio12","bio1","bio4","bio15","rsds"]
EXT=["bio12","bio1","warm_excess","cold_deficit","bio15","rsds"]
TRAITS=["chroma","angle","outline"]
ENDPOINTS=[f"{a}_{b}" for b in TRAITS for a in
           ["delta_mean","delta_variance","delta_direction","delta_middle",
            "delta_high","delta_low","loglinear","logquadratic"]]
MODELS={"signed5":(PRED,"all"),"thermal_replace":(EXT,"all"),
        "thermal_full":(PRED+["warm_excess","cold_deficit"],"all"),
        "signed5_continent":(PRED,"within"),"thermal_replace_continent":(EXT,"within"),
        "thermal_replace_focal":(EXT,"focal")}
BENCH="9c0b2d929c5ec24ee27ce5a1a360ac006795bc410e621f33661b69afaa7e460c"
THERMAL="30d2e9537f470f7925372f16f166ca2ea941ae8e93c35f28ea716f7ad1b30ce5"
HASHES={"chelsa_bio05":"90078d99eeb0b08dd1a115a5ffa60b7c19e5849686854db950283cbac9d3817d",
        "chelsa_bio06":"223c1c95fdafdf9a16a540b80018b3d9b7e38091dc070c30be6e8c455f182f89"}
TOL=1e-9

def check_archive(name,sha):
    path=ROOT/"private"/name
    assert hashlib.sha256(path.read_bytes()).hexdigest()==sha
    z=ZipFile(path);assert z.testzip() is None
    return z

def read_bench():
    with check_archive("azami_pr261.zip",BENCH) as z:
        old=pd.read_csv(z.open("regional_vectors.csv"),dtype={"region":str,"continent":str})
    assert len(old)==402 and not old.duplicated(K).any()
    return old

def sample_temperature(frame):
    import requests
    from analysis.v4 import s1_s2_extreme_environment as E
    with check_archive("azami_pr146.zip",THERMAL) as z:
        receipt=json.loads(z.read("environment_source_receipt.json"))
    assert receipt["status"]=="ALL_REQUESTED_REAL_RASTERS_SAMPLED"
    temp=ROOT/"temp";temp.mkdir(parents=True,exist_ok=True)
    source={r["variable"]:r for r in receipt["sources"]}
    values=[];records=[]
    for name,sha in HASHES.items():
        r=source[name];assert r["download_sha256"]==sha
        path=temp/(name+"_thermal.tif")
        if not path.exists():
            # Exact previously successful public source only; no fallback or access escalation.
            with requests.get(r["url"],stream=True,timeout=(25,100),
                              headers={"User-Agent":"azami-part2-thermal-20261211"}) as response:
                response.raise_for_status()
                n=0
                with path.open("wb") as out:
                    for chunk in response.iter_content(chunk_size=1024*1024):
                        n+=len(chunk);assert n<=E.MAX_BYTES
                        out.write(chunk)
                assert n==r["download_bytes"]
        assert E.sha256(path)==sha
        v,d=E.sample_grid(path,name,frame)
        for k in ("width","height","crs","scale","offset","source_dtype","variable_unit"):
            assert d[k]==r[k],(name,k,d[k],r[k])
        assert np.isfinite(v).all()
        records.append(dict(**d,source_sha256=sha,url=r["url"]))
        values.append(v)
    return np.column_stack(values),records

def thermal_features(bio1,bio5,bio6,scale):
    assert np.isfinite(scale) and scale>0
    h=(bio5-bio1)/scale;c=(bio1-bio6)/scale
    np.testing.assert_allclose(h+c,(bio5-bio6)/scale,atol=TOL)
    return np.column_stack((h,c,h+c,(h-c)/2))

def group_thermal(sp,sn,si,values,old):
    from analysis.v5 import part2_native_calibrated_redistribution as P
    frame=pd.concat([sn,si],ignore_index=True);n=len(sn);m=len(si)
    raw=frame.chelsa_bio01.to_numpy(float);sd=raw[:n].std()
    x=thermal_features(raw,values[:,0],values[:,1],sd)
    names,user=np.unique(frame.user_id.astype(str).to_numpy(),return_inverse=True)
    fold=np.array([P.S.M.fold(v) for v in names])[user]
    ni=np.arange(n);ii=np.arange(n,n+m);ng=P.U.group(ni,user,fold)
    roster=set(old[old.species==sp][KEY].itertuples(index=False,name=None));seen=set();rows=[]
    for comp,src,idx in (("introduced_vs_native",si,ii),("native_leave_region_out",sn,ni)):
        for scale,region,continent,mask in P.S.groups(src):
            key=(sp,comp,scale,str(region),str(continent))
            if key not in roster:continue
            assert key not in seen;seen.add(key)
            a=ng if comp=="introduced_vs_native" else P.U.group(ni[~mask],user,fold)
            b=P.U.group(idx[mask],user,fold)
            for mode in ("record","observer"):
                w=a["weights"][mode];v=b["weights"][mode]
                u=w@x[a["ix"]];t=v@x[b["ix"]]
                row=dict(zip(KEY,key),weight=mode,native_bio1_sd=sd)
                for k,r,s in zip(("warm_excess","cold_deficit","thermal_range","thermal_asymmetry"),u,t):
                    row[f"reference_{k}"]=r;row[f"target_{k}"]=s;row[k]=s-r
                rows.append(row)
    assert roster==seen
    return rows

def design(g,pred,scope,mask):
    mask=mask.copy();c=g.continent.to_numpy();x=g[pred].to_numpy(float)
    if scope=="within":
        u,n=np.unique(c[mask],return_counts=True);mask&=~np.isin(c,u[n==1])
    if scope=="focal":
        mask&=(c==("7" if g.comparison.iloc[0]=="introduced_vs_native" else "1"))
    n=int(mask.sum())
    if n<20:return None,mask
    X=np.column_stack((np.ones(n),x[mask]))
    if scope=="within":
        u=np.unique(c[mask]);X=np.column_stack((X,*[(c[mask]==v).astype(float) for v in u[1:]]))
    k=X.shape[1]
    if n-k<10 or np.linalg.matrix_rank(X)!=k:return None,mask
    return X,mask

def operators(X,pred):
    A=np.linalg.pinv(X)
    names=["intercept"]+pred
    rows=list(A[:len(names)])
    if "warm_excess" in names and "cold_deficit" in names:
        rows.append(A[names.index("warm_excess")]-A[names.index("cold_deficit")])
        names.append("warm_minus_cold")
    return A,np.asarray(rows),names

def fit(X,y,pred):
    A,L,names=operators(X,pred);b=L@y;e=y-X@(A@y);h=np.sum(X*A.T,axis=1)
    se=np.full(len(names),np.nan)
    if np.max(h)<1-1e-10:se=np.sqrt((L*L)@((e/(1-h))**2))
    q=student.ppf(.975,len(y)-X.shape[1]);ss=np.sum((y-y.mean())**2)
    return b,se,b-q*se,b+q*se,1-(e@e)/ss if ss>1e-15 else np.nan,float(np.linalg.cond(X)),names

def fwl(g,y):
    x=g[PRED].to_numpy(float)
    z=np.column_stack((np.ones(len(g)),x[:,[0,1,3,4]]))
    Q=np.linalg.pinv(z);a=x[:,2]-z@(Q@x[:,2]);v=y-z@(Q@y)
    hc=g[["warm_excess","cold_deficit"]].to_numpy(float);hc-=z@(Q@hc)
    p=hc@(np.linalg.pinv(hc)@a);r=a-p
    base=a@a;den=r@r
    assert base>0
    np.testing.assert_allclose([p@v+r@v,p@p+den],[a@v,base],atol=TOL)
    return dict(original_bio4=(a@v)/base,projected_contribution=(p@v)/base,
                residual_contribution=(r@v)/base,projected_fraction=(p@p)/base,
                remaining_bio4=(r@v)/den if den>1e-12 else np.nan,
                residual_variance_fraction=den/base)

def regress(w):
    coef=[];omit=[];dec=[]
    for key,g in w.groupby(GROUP,sort=True):
        meta=dict(zip(GROUP,key));g=g.reset_index(drop=True)
        for ep in ENDPOINTS:
            y=g[ep].to_numpy(float);valid=np.isfinite(y)
            dec.append(dict(**meta,endpoint=ep,n=int(valid.sum()),**fwl(g[valid],y[valid])))
            for model,(pred,scope) in MODELS.items():
                X,m=design(g,pred,scope,valid)
                if X is None:
                    coef.append(dict(**meta,endpoint=ep,model=model,n=int(m.sum()),term="unavailable"));continue
                b,se,lo,hi,r2,cond,names=fit(X,y[m],pred)
                for i,term in enumerate(names):
                    coef.append(dict(**meta,endpoint=ep,model=model,n=int(m.sum()),term=term,
                        coefficient=b[i],hc3=se[i],lower=lo[i],upper=hi[i],r2=r2,condition=cond))
                for kind,col in (("region","region"),("continent","continent")):
                    for val in sorted(g[col].unique()):
                        X1,m1=design(g,pred,scope,valid&(g[col]!=val).to_numpy())
                        bb=operators(X1,pred)[1]@y[m1] if X1 is not None else np.full(len(names),np.nan)
                        for i,term in enumerate(names):
                            if term not in ("bio4","warm_excess","cold_deficit","warm_minus_cold"):continue
                            omit.append(dict(**meta,endpoint=ep,model=model,scope=kind,omitted=val,
                                n=int(m1.sum()),term=term,coefficient=bb[i]))
    return pd.DataFrame(coef),pd.DataFrame(omit),pd.DataFrame(dec)

def conditional(w,f):
    f=f[(f.scale=="TDWG3")&f.weight.isin(["record","observer"])&(f.floor=="represented")&(f.functional=="full")].copy()
    assert len(f)==402*2*6 and not f.duplicated(K+["domain","endpoint"]).any()
    pred_cols=list(dict.fromkeys(PRED+EXT))
    check=f.merge(w[K+[f"target_{a}_{tr}" for a in ("low","high") for tr in TRAITS]],on=K,validate="many_to_one")
    v=np.array([row["target_"+row["endpoint"]] for row in check.to_dict("records")])
    err=float(np.max(abs(v-check.actual.to_numpy())));assert err<TOL
    z=f.pivot(index=K+["domain"],columns="endpoint",values=["residual_lower","residual_upper"])
    z.columns=["_".join(a) for a in z.columns]
    z=z.reset_index().merge(w[K+pred_cols],on=K,validate="many_to_one");assert len(z)==804
    out=[];omit=[]
    for k,g in z.groupby(GROUP+["domain"],sort=True):
        meta=dict(zip(GROUP+["domain"],k));g=g.reset_index(drop=True)
        allrows=np.ones(len(g),bool)
        for model,(pred,scope) in MODELS.items():
            X,m=design(g,pred,scope,allrows)
            if X is None:
                out.append(dict(**meta,model=model,endpoint="all",term="unavailable",n=int(m.sum())));continue
            _,L,names=operators(X,pred)
            ops=[]
            for kind,col in (("region","region"),("continent","continent")):
                for val in sorted(g[col].unique()):
                    X1,m1=design(g,pred,scope,allrows&(g[col]!=val).to_numpy())
                    ops.append((kind,val,m1,operators(X1,pred)[1] if X1 is not None else None))
            for tr in TRAITS:
                a=g[f"residual_lower_low_{tr}"].to_numpy();b=g[f"residual_upper_low_{tr}"].to_numpy()
                c=g[f"residual_lower_high_{tr}"].to_numpy();d=g[f"residual_upper_high_{tr}"].to_numpy()
                for label,lo,hi in (("low",a,b),("high",c,d),("direction",c-b,d-a),("middle",-b-d,-a-c)):
                    def bounds(P,l,h):
                        return np.maximum(P,0)@l+np.minimum(P,0)@h,np.maximum(P,0)@h+np.minimum(P,0)@l
                    l,h=bounds(L,lo[m],hi[m]);mid=L@((lo[m]+hi[m])/2)
                    assert np.all(l<=mid+TOL) and np.all(mid<=h+TOL)
                    for i,term in enumerate(names):
                        out.append(dict(**meta,model=model,endpoint=label+"_"+tr,n=int(m.sum()),term=term,lower=l[i],upper=h[i],midpoint=mid[i]))
                    for kind,val,m1,L1 in ops:
                        l,h=bounds(L1,lo[m1],hi[m1]) if L1 is not None else (np.full(len(names),np.nan),np.full(len(names),np.nan))
                        for i,term in enumerate(names):
                            if term not in ("bio4","warm_excess","cold_deficit","warm_minus_cold"):continue
                            omit.append(dict(**meta,model=model,endpoint=label+"_"+tr,scope=kind,omitted=val,n=int(m1.sum()),term=term,lower=l[i],upper=h[i]))
    return pd.DataFrame(out),pd.DataFrame(omit),err

def self_test():
    rng=np.random.default_rng(1206);n=80
    g=pd.DataFrame(rng.normal(size=(n,7)),columns=PRED+["warm_excess","cold_deficit"])
    g["continent"]=np.repeat(["7","8"],40);g["comparison"]="introduced_vs_native"
    x=thermal_features(np.array([10.,12.]),np.array([20.,23.]),np.array([2.,-1.]),2.)
    np.testing.assert_allclose(x,[[5.,4.,9.,.5],[5.5,6.5,12.,-.5]])
    X,m=design(g,EXT,"all",np.ones(n,bool));coef=np.arange(X.shape[1],dtype=float)
    y=X@coef;b,*_,names=fit(X,y,EXT)
    np.testing.assert_allclose(b[:-1],coef,atol=TOL)
    np.testing.assert_allclose(b[-1],coef[names.index("warm_excess")]-coef[names.index("cold_deficit")],atol=TOL)
    a=fwl(g,rng.normal(size=n));np.testing.assert_allclose(a["original_bio4"],a["projected_contribution"]+a["residual_contribution"],atol=TOL)
    _,L,_=operators(X,EXT)
    lo=y-1;hi=y+1;l=np.maximum(L,0)@lo+np.minimum(L,0)@hi;h=np.maximum(L,0)@hi+np.minimum(L,0)@lo
    for _ in range(100):
        q=L@(y+rng.uniform(-1,1,n));assert np.all(l<=q+TOL) and np.all(q<=h+TOL)
    print("PASS thermal identities, coefficient contrast, covariance split and interval bounds",flush=True)

def main():
    self_test()
    from analysis.v5 import part2_signed_five_axis_regional as P
    from analysis.v5 import part2_native_calibrated_redistribution as R
    A,N,T=R.A,R.N,R.T
    bench=read_bench();old=P.load(234,"regional.csv");old=old[old.weight.isin(P.WEIGHTS)].copy()
    support=P.load(234,"support.csv").set_index(KEY)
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
    verify=P.add_endpoints(pd.DataFrame(rows));assert not verify.duplicated(K).any()
    v=verify.merge(bench,on=K,validate="one_to_one",suffixes=("","_old"));assert len(v)==402
    nums=[c for c in verify if c not in K and c!="replay_error"]
    delta=float(max(np.nanmax(abs(v[c]-v[c+"_old"])) for c in nums));assert delta<TOL,delta
    frame=pd.concat([pd.concat([sn,si],ignore_index=True) for _,sn,si in parts],ignore_index=True)
    values,receipt=sample_temperature(frame)
    ext=[];start=0
    for sp,sn,si in parts:
        stop=start+len(sn)+len(si);ext.extend(group_thermal(sp,sn,si,values[start:stop],bench));start=stop
    assert start==len(values)==161089
    w=bench.merge(pd.DataFrame(ext),on=K,validate="one_to_one");assert len(w)==402
    np.testing.assert_allclose(w.thermal_range,w.warm_excess+w.cold_deficit,atol=TOL)
    c,o,d=regress(w);b,bo,re=conditional(w,P.load(243,"effects.csv"))
    OUT.mkdir(parents=True,exist_ok=False)
    tables={"regional_thermal_vectors":w,"regression":c,"omissions":o,"bio4_covariance_partition":d,
            "conditional_bounds":b,"conditional_omissions":bo}
    for k,x in tables.items():
        assert not set(x)&{"obs_id","user_id","latitude","longitude","siteid"}
        x.to_csv(OUT/(k+".csv"),index=False)
    result=dict(status="COMPLETE",cohort=total,groups=201,rows={k:len(v) for k,v in tables.items()},
        prior_vector_replay=delta,conditional_frequency_replay=re,source_receipts=receipt,
        prior_archive_sha256=BENCH,extreme_archive_sha256=THERMAL,synthetic_checks="PASS",aggregate_only=True,causal_selection=False)
    (OUT/"receipt.json").write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")
    print(json.dumps(result,indent=2),flush=True)

if __name__=="__main__":
    if "--self-test" in sys.argv:self_test()
    else:main()
