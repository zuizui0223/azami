"""Fixed five-axis regional centroid and floral sorting audit; aggregate only."""
import hashlib
import json
import sys
from pathlib import Path
from zipfile import ZipFile
import numpy as np
import pandas as pd
from scipy.stats import t as student

ROOT=Path("work/submission")
OUT=ROOT/"part2_signed_five_axis_regional"
SHA={234:"02615e39ee78e2e775d924c4cf0e9a2370cae81139a21614944c73bd2bb866a2",
     256:"58be8e243b1f3bb63f4f3ce0ed47e3945ba7c00e0c12cdd6707296a87de28ed9",
     243:"a1abe903f072fad54748e1b3ff971c64a83d937b6745fbe13f2887b872699ec3"}
AXES=["chelsa_bio12","chelsa_bio01","chelsa_bio04","chelsa_bio15","chelsa_rsds_mean"]
NAMES=["bio12","bio1","bio4","bio15","rsds"]
TRAITS=["chroma","angle","outline"]
KEY=["species","comparison","scale","region","continent"]
K=KEY+["weight"]
INTRO="introduced_vs_native"
NATIVE="native_leave_region_out"
WEIGHTS=["record","observer"]
COUNTS={"Cirsium arvense":(40,50),"Cirsium vulgare":(37,74)}
MODELS={"signed5":NAMES,"radius_TV":["radius","annual_TV"],
        "signed5_radius_TV":NAMES+["radius","annual_TV"]}
ENDPOINTS=[f"{a}_{b}" for b in TRAITS for a in
           ["delta_mean","delta_variance","delta_direction","delta_middle",
            "delta_high","delta_low","loglinear","logquadratic"]]
TOL=1e-9

def load(n,name):
    p=ROOT/"private"/f"azami_pr{n}.zip"
    assert hashlib.sha256(p.read_bytes()).hexdigest()==SHA[n]
    with ZipFile(p) as z:
        assert z.testzip() is None
        return pd.read_csv(z.open(name),dtype={k:str for k in
            ["region","continent","region_code","parent_code"]},low_memory=False)

def fit(x,y):
    X=np.column_stack((np.ones(len(x)),x));n,k=X.shape
    if n<20 or np.linalg.matrix_rank(X)<k:return None
    A=np.linalg.pinv(X);b=A@y;e=y-X@b
    h=np.einsum("ij,ji->i",X,A)
    se=np.full(k,np.nan)
    if np.max(h)<1-1e-10:se=np.sqrt((A*A)@((e/(1-h))**2))
    q=student.ppf(.975,n-k)
    sst=np.sum((y-y.mean())**2)
    return dict(A=A,b=b,se=se,lo=b-q*se,hi=b+q*se,
                r2=1-np.sum(e*e)/sst if sst>1e-15 else np.nan,
                condition=float(np.linalg.cond(X)))

def interval(A,lo,hi):
    assert np.all(lo<=hi+TOL)
    p=np.maximum(A,0);m=np.minimum(A,0)
    return p@lo+m@hi,p@hi+m@lo

def add_endpoints(w):
    for tr in TRAITS:
        for arm in ("reference","target"):
            w[f"{arm}_middle_{tr}"]=1-w[f"{arm}_low_{tr}"]-w[f"{arm}_high_{tr}"]
        w[f"delta_direction_{tr}"]=w[f"delta_high_{tr}"]-w[f"delta_low_{tr}"]
        w[f"delta_middle_{tr}"]=-w[f"delta_high_{tr}"]-w[f"delta_low_{tr}"]
        cols=[f"{arm}_{level}_{tr}" for arm in ("reference","target") for level in ("low","middle","high")]
        ok=(w[cols]>0).all(axis=1)
        l=np.log(w.loc[ok,cols[3:]].to_numpy()/w.loc[ok,cols[:3]].to_numpy())
        w[f"loglinear_{tr}"]=np.nan;w[f"logquadratic_{tr}"]=np.nan
        w.loc[ok,f"loglinear_{tr}"]=(l[:,2]-l[:,0])/2
        w.loc[ok,f"logquadratic_{tr}"]=(l[:,0]+l[:,2])/2-l[:,1]
    return w

def old_two_axes(d):
    d=d[(d.comparison==INTRO)&(d.background=="buffer200km")&(d.weight=="record")&
        (d.adjustment=="raw")&(d.label=="unconditional")&(d.geography=="TDWG3")&
        (~d.pooled_sparse)].copy()
    assert not d.duplicated(["species","arm","region_code","variable"]).any()
    assert (d.mass>0).all() and np.max(np.minimum(d.centroid_anchor_low,d.centroid_anchor_high))<TOL
    d["signed"]=np.sqrt(d.centroid_anchor_high/d.mass)-np.sqrt(d.centroid_anchor_low/d.mass)
    d["comparison"]=np.where(d.arm=="target",INTRO,NATIVE)
    d.loc[d.arm=="reference","signed"]/=1-d.loc[d.arm=="reference","mass"]
    d["scale"]="TDWG3";d["region"]=d.region_code;d["continent"]=d.parent_code
    return d.pivot(index=KEY,columns="variable",values="signed").reset_index()

def collect_species(sp,sn,si,x,t,old,support,scales,rows,seen,errors):
    from analysis.v5 import part2_native_calibrated_redistribution as P
    U,F,R,S=P.U,P.F,P.R,P.S
    assert tuple(P.TRAITS)==tuple(TRAITS)
    raw=sn[AXES].to_numpy(float);mu=raw.mean(0);sd=raw.std(0)
    sc=scales[scales.species==sp].set_index("variable").loc[AXES]
    np.testing.assert_allclose(mu,sc.native_mean,atol=TOL,rtol=1e-10)
    np.testing.assert_allclose(sd,sc.native_sd,atol=TOL,rtol=1e-10)
    frame=pd.concat([sn,si],ignore_index=True);n=len(sn);m=len(si)
    X=np.vstack((x,t))
    np.testing.assert_allclose(X,(frame[AXES].to_numpy(float)-mu)/sd,atol=TOL,rtol=1e-10)
    yn,yi=F.zscale(sn[R.cols()].to_numpy(float),si[R.cols()].to_numpy(float))
    cut=np.quantile(yn,[.2,.8],axis=0);Y=np.vstack((yn,yi))
    names,user=np.unique(frame.user_id.astype(str).to_numpy(),return_inverse=True)
    fold=np.array([S.M.fold(v) for v in names])[user]
    ni=np.arange(n);ii=np.arange(n,n+m);ng=U.group(ni,user,fold)
    roster=set(old[old.species==sp][KEY].itertuples(index=False,name=None))
    for comparison,source,ind in ((INTRO,si,ii),(NATIVE,sn,ni)):
        for scale,region,continent,mask in S.groups(source):
            if scale!="TDWG3":continue
            key=(sp,comparison,scale,str(region),str(continent))
            if key not in roster:continue
            assert key not in seen;seen.add(key)
            a=ng if comparison==INTRO else U.group(ni[~mask],user,fold)
            b=U.group(ind[mask],user,fold)
            sup=support.loc[key]
            for arm,g in (("reference",a),("target",b)):
                assert len(g["ix"])==int(sup[f"{arm}_records"])
                assert len(g["users"])==int(sup[f"{arm}_observers"])
            assert min(len(a["ix"]),len(b["ix"]))>=20 and min(len(a["users"]),len(b["users"]))>=10
            for mode in WEIGHTS:
                g=old.loc[(old.species==sp)&(old.comparison==comparison)&
                          (old.region==str(region))&(old.continent==str(continent))&(old.weight==mode)]
                assert len(g)==13
                g=g.set_index("endpoint").loc[list(P.ENDPOINTS)]
                w=a["weights"][mode];v=b["weights"][mode]
                xa=w@X[a["ix"]];xb=v@X[b["ix"]]
                ya=P.stats(Y[a["ix"]],w,cut);yb=P.stats(Y[b["ix"]],v,cut)
                err=float(max(np.max(abs(ya-g.reference)),np.max(abs(yb-g.target)),np.max(abs(yb-ya-g.delta))))
                assert err<TOL,(key,mode,err)
                errors.append(err)
                row=dict(zip(KEY,key),weight=mode,annual_TV=float(g.annual_TV.iloc[0]),
                         flowering_TV=float(g.flowering_TV.iloc[0]),target_records=len(b["ix"]),
                         target_observers=len(b["users"]),replay_error=err,radius=float(np.linalg.norm(xb-xa)))
                for i,k in enumerate(NAMES):
                    row[f"reference_{k}"]=xa[i];row[f"target_{k}"]=xb[i];row[k]=xb[i]-xa[i]
                for i,k in enumerate(P.ENDPOINTS):
                    row[f"reference_{k}"]=ya[i];row[f"target_{k}"]=yb[i];row[f"delta_{k}"]=yb[i]-ya[i]
                rows.append(row)
    assert len(roster)==len(seen&roster)

def regress(w):
    rows=[];omits=[]
    for k,g in w.groupby(["species","comparison","weight"],sort=True):
        meta=dict(zip(["species","comparison","weight"],k))
        for model,pred in MODELS.items():
            for ep in ENDPOINTS:
                h=g.dropna(subset=pred+[ep]);x=h[pred].to_numpy();y=h[ep].to_numpy()
                q=fit(x,y);names=["intercept"]+pred
                if q is None:
                    rows.append(dict(**meta,model=model,endpoint=ep,n=len(h),term="unavailable"))
                    continue
                for i,term in enumerate(names):
                    rows.append(dict(**meta,model=model,endpoint=ep,n=len(h),term=term,
                        coefficient=q["b"][i],hc3=q["se"][i],lower=q["lo"][i],upper=q["hi"][i],
                        r2=q["r2"],condition=q["condition"]))
                for scope,groups in (("region",h.region),("continent",h.continent)):
                    for name in sorted(groups.unique()):
                        keep=(groups!=name).to_numpy();q1=fit(x[keep],y[keep])
                        for i,term in enumerate(names):
                            omits.append(dict(**meta,model=model,endpoint=ep,scope=scope,omitted=name,
                                n=int(keep.sum()),term=term,coefficient=q1["b"][i] if q1 is not None else np.nan))
    return pd.DataFrame(rows),pd.DataFrame(omits)

def residuals(w,old,f):
    f=f[(f.scale=="TDWG3")&(f.weight.isin(WEIGHTS))&(f.floor=="represented")&(f.functional=="full")].copy()
    assert not f.duplicated(K+["domain","endpoint"]).any()
    a=old[old.endpoint.str.startswith(("low_","high_"))][K+["endpoint","target"]]
    check=f.merge(a,on=K+["endpoint"],validate="many_to_one")
    assert len(check)==len(f)
    err=float(np.max(abs(check.actual-check.target)));assert err<TOL
    z=f.pivot(index=K+["domain"],columns="endpoint",values=["residual_lower","residual_upper"])
    z.columns=["_".join(k) for k in z.columns]
    z=z.reset_index().merge(w[K+NAMES+["radius","annual_TV"]],on=K,validate="many_to_one")
    assert len(z)==402*2
    rows=[];omits=[]
    for k,g in z.groupby(["species","comparison","weight","domain"],sort=True):
        meta=dict(zip(["species","comparison","weight","domain"],k))
        for model,pred in MODELS.items():
            x=g[pred].to_numpy();q=fit(x,np.zeros(len(x)));names=["intercept"]+pred
            if q is None:
                rows.append(dict(**meta,model=model,endpoint="all",term="unavailable",n=len(x)))
                continue
            A=q["A"];ofs=[]
            for scope,groups in (("region",g.region),("continent",g.continent)):
                for name in sorted(groups.unique()):
                    keep=(groups!=name).to_numpy();q1=fit(x[keep],np.zeros(int(keep.sum())))
                    ofs.append((scope,name,keep,q1))
            for tr in TRAITS:
                l0=g[f"residual_lower_low_{tr}"].to_numpy();l1=g[f"residual_upper_low_{tr}"].to_numpy()
                h0=g[f"residual_lower_high_{tr}"].to_numpy();h1=g[f"residual_upper_high_{tr}"].to_numpy()
                for ep,lo,hi in (("low",l0,l1),("high",h0,h1),("direction",h0-l1,h1-l0),("middle",-l1-h1,-l0-h0)):
                    L,H=interval(A,lo,hi);mid=A@((lo+hi)/2)
                    assert np.all(mid>=L-TOL) and np.all(mid<=H+TOL)
                    for i,term in enumerate(names):
                        rows.append(dict(**meta,model=model,endpoint=ep+"_"+tr,n=len(x),term=term,
                            lower=L[i],upper=H[i],midpoint=mid[i]))
                    for scope,name,keep,q1 in ofs:
                        L,H=interval(q1["A"],lo[keep],hi[keep]) if q1 is not None else (np.full(len(names),np.nan),np.full(len(names),np.nan))
                        for i,term in enumerate(names):
                            omits.append(dict(**meta,model=model,endpoint=ep+"_"+tr,scope=scope,
                                omitted=name,n=int(keep.sum()),term=term,lower=L[i],upper=H[i]))
    return pd.DataFrame(rows),pd.DataFrame(omits),err

def alignment(reg):
    z=reg[(reg.model.isin(["signed5","signed5_radius_TV"]))&(reg.term.isin(NAMES))]
    out=[]
    for k,g in z.groupby(["species","model","endpoint"],sort=True):
        q=g.pivot(index=["comparison","weight"],columns="term",values="coefficient").reindex(columns=NAMES)
        for a,b in (((INTRO,"record"),(INTRO,"observer")),((NATIVE,"record"),(NATIVE,"observer")),
                    ((INTRO,"record"),(NATIVE,"record")),((INTRO,"observer"),(NATIVE,"observer"))):
            if a not in q.index or b not in q.index:continue
            x=q.loc[a].to_numpy();y=q.loc[b].to_numpy();nx=np.linalg.norm(x);ny=np.linalg.norm(y)
            out.append(dict(zip(["species","model","endpoint"],k),comparison_a=a[0],weight_a=a[1],
                comparison_b=b[0],weight_b=b[1],norm_a=nx,norm_b=ny,
                cosine=float(x@y/(nx*ny)) if nx*ny>1e-15 else np.nan))
    return pd.DataFrame(out)

def self_test():
    rng=np.random.default_rng(119)
    x=rng.normal(size=(60,5));X=np.column_stack([np.ones(len(x)),x]);b=np.arange(6.)
    y=X@b;q=fit(x,y);np.testing.assert_allclose(q["b"],b,atol=1e-10)
    lo,hi=interval(q["A"],y,y);np.testing.assert_allclose(lo,b,atol=1e-10);np.testing.assert_allclose(hi,b,atol=1e-10)
    for _ in range(100):
        u=rng.uniform(-1,1,len(y));v=q["A"]@(y+u);lo,hi=interval(q["A"],y-1,y+1)
        assert np.all(v>=lo-TOL) and np.all(v<=hi+TOL)
    assert fit(x[:19],y[:19]) is None
    assert fit(np.column_stack([x[:,0],x[:,0]]),y) is None
    row={}
    for tr in TRAITS:
        for arm in ("reference","target"):
            row[f"{arm}_low_{tr}"]=.2 if arm=="reference" else .1
            row[f"{arm}_high_{tr}"]=.2 if arm=="reference" else .3
        row[f"delta_low_{tr}"]=-.1;row[f"delta_high_{tr}"]=.1
    a=add_endpoints(pd.DataFrame([row]))
    np.testing.assert_allclose(a.loglinear_chroma,.5*np.log(3))
    a.loc[0,"target_low_chroma"]=0
    assert np.isnan(add_endpoints(a).loglinear_chroma.iloc[0])
    print("PASS fixed slopes, rank/support gates, interval bounds, log-ratio zero handling",flush=True)

def main():
    self_test()
    from analysis.v5 import part2_native_calibrated_redistribution as P
    A,N,T=P.A,P.N,P.T
    old=load(234,"regional.csv");old=old[old.weight.isin(WEIGHTS)].copy()
    assert len(old)==201*2*13 and not old.duplicated(K+["endpoint"]).any()
    np.testing.assert_allclose(old.target-old.reference,old.delta,atol=TOL)
    support=load(234,"support.csv").set_index(KEY);assert support.index.is_unique
    scales=load(256,"native_scale.csv");assert len(scales)==10
    replay=old_two_axes(load(256,"regional.csv"))
    f=load(243,"effects.csv")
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
    rows=[];seen=set();errors=[];total=0
    for sp,g in wild.groupby("taxon_name",sort=True):
        env,_=N._background_species_audit(auth,land.dropna(subset=list(N.VARIABLES)),sp,land)
        sn,si,_,x,t=T.cohort(sp,g.sort_values("obs_id",kind="stable"),env,ref_ids)
        total+=len(sn)+len(si)
        collect_species(sp,sn,si,x,t,old,support,scales,rows,seen,errors)
        print(sp,"regional means and phenotype benchmark replay complete",flush=True)
    assert total==161089 and len(seen)==201 and len(rows)==402
    w=add_endpoints(pd.DataFrame(rows))
    assert not w.duplicated(K).any()
    for sp,g in w[w.weight=="record"].groupby("species"):
        assert (int((g.comparison==NATIVE).sum()),int((g.comparison==INTRO).sum()))==COUNTS[sp]
    r=w[w.weight=="record"].merge(replay,on=KEY,validate="one_to_one")
    assert len(r)==201
    re=float(max(np.max(abs(r.bio15-r.chelsa_bio15)),np.max(abs(r.rsds-r.chelsa_rsds_mean))))
    assert re<TOL,re
    reg,omits=regress(w);rb,ro,rerr=residuals(w,old,f);al=alignment(reg)
    OUT.mkdir(parents=True,exist_ok=False)
    tables={"regional_vectors":w,"regression":reg,"omissions":omits,
            "conditional_bounds":rb,"conditional_omissions":ro,"alignment":al}
    for name,tab in tables.items():
        assert not set(tab)&{"obs_id","user_id","latitude","longitude","siteid"}
        tab.to_csv(OUT/f"{name}.csv",index=False)
    rec=dict(status="COMPLETE",cohort=total,groups=len(seen),rows={k:len(v) for k,v in tables.items()},
        PR234_endpoint_max_error=max(errors),PR256_two_axis_record_replay=re,PR243_target_replay=rerr,
        source_sha256=SHA,synthetic_checks="PASS",aggregate_only=True,causal_selection=False)
    (OUT/"receipt.json").write_text(json.dumps(rec,indent=2,allow_nan=False)+"\n")
    print(json.dumps(rec,indent=2),flush=True)

if __name__=="__main__":
    if "--self-test" in sys.argv:self_test()
    else:main()
