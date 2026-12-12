"""Part II fixed observation-level support and BIO4 slope diagnostic. Aggregate only."""
import hashlib
import json
import sys
from pathlib import Path
from zipfile import ZipFile
import numpy as np
import pandas as pd
from scipy.stats import t as student

ROOT = Path("work/submission")
OUT = ROOT / "part2_site_latitude_season_bio4"
BENCH = ROOT / "private/pr273_reference.zip"
BENCH_SHA = "14f11ab12dbd3a71f9404bcdf359b016dc36a2ecdf5c3ef42d10846dd9e11f1b"
TRAITS = ("chroma", "angle", "outline")
LEVELS = ("mean", "low", "middle", "high")
AXES = ("chelsa_bio12", "chelsa_bio01", "chelsa_bio04", "chelsa_bio15", "chelsa_rsds_mean")
SPECS = (("primary", 1., 5.), ("fine", .5, 2.5), ("coarse", 2., 5.))
TOL = 1e-8

def weight(u, mode):
    if mode == "record":
        return np.full(len(u), 1./len(u))
    _, inv, counts = np.unique(u, return_inverse=True, return_counts=True)
    return 1. / (len(counts)*counts[inv])

def count_unique_bin_observer(code, u, k):
    pairs = np.unique(np.column_stack((code, u)), axis=0)
    return np.bincount(pairs[:, 0], minlength=k)

def make_cells(x, lat, month, a, b, cw, lw):
    f = np.column_stack((np.floor(x/cw+.5), np.floor(np.abs(lat)/lw), month)).astype(np.int64)
    _, code = np.unique(f[np.r_[a,b]], axis=0, return_inverse=True)
    return code[:len(a)], code[len(a):], int(code.max()+1)

def balance_cells(ca, cb, ua, ub, wa, wb, k):
    na, nb = [np.bincount(c, minlength=k) for c in (ca, cb)]
    oa = count_unique_bin_observer(ca, ua, k)
    ob = count_unique_bin_observer(cb, ub, k)
    pa, pb = [np.bincount(c, weights=w, minlength=k) for c,w in ((ca,wa),(cb,wb))]
    ok = (na>=10)&(nb>=10)&(oa>=5)&(ob>=5)
    m = np.minimum(pa,pb)*ok
    alpha = float(m.sum())
    ha, hb = ok[ca], ok[cb]
    fa = np.divide(m,pa,out=np.zeros(k),where=pa>0)
    fb = np.divide(m,pb,out=np.zeros(k),where=pb>0)
    ma, mb = wa*fa[ca], wb*fb[cb]
    if alpha > 0:
        ma /= alpha
        mb /= alpha
        np.testing.assert_allclose(np.bincount(ca,weights=ma,minlength=k),m/alpha,atol=TOL,rtol=0)
        np.testing.assert_allclose(np.bincount(cb,weights=mb,minlength=k),m/alpha,atol=TOL,rtol=0)
    return ha,hb,ma,mb,alpha,int(ok.sum()),float(pa[ok].sum()),float(pb[ok].sum())

def ess(w):
    return float(w.sum()**2/(w@w)) if w@w>0 else 0.

def info(u,g,w,x):
    hit = w>0
    if not hit.any():
        return dict(records=0,observers=0,blocks=0,ess=0.,block_ess=0.,bio4_sd=np.nan)
    p=w[hit]/w[hit].sum()
    v=x[hit,2]
    _,i=np.unique(g[hit],return_inverse=True)
    bg=np.bincount(i,weights=p)
    return dict(records=int(hit.sum()),observers=len(np.unique(u[hit])),blocks=len(bg),
                ess=ess(p),block_ess=ess(bg),bio4_sd=float(np.sqrt(p@((v-p@v)**2))))

def fit(X,Y,w):
    hit = w>0
    if hit.sum() < max(20, X.shape[1]+2):
        return None
    X0,Y0,w0=X[hit],Y[hit],w[hit]
    root=np.sqrt(w0)
    xw=X0*root[:,None]
    coef,_,rank,s=np.linalg.lstsq(xw,Y0*root[:,None],rcond=None)
    if rank!=X.shape[1] or s[-1]<=0 or s[0]/s[-1]>=1e6:
        return None
    inv=np.linalg.inv(xw.T@xw)
    e=Y0-X0@coef
    influence=(w0*(X0@inv[:,3]))[:,None]*e
    return coef[3],influence,hit,float(s[0]/s[-1])

def contrast_cluster(fa,fb,ga,gb):
    _,sa,ha,_=fa
    _,sb,hb,_=fb
    g0,g1=ga[ha],gb[hb]
    _,ix=np.unique(np.r_[g0,g1],return_inverse=True)
    h0,h1=ix[:len(g0)],ix[len(g0):]
    n0,n1=len(np.unique(h0)),len(np.unique(h1))
    ng=int(ix.max()+1)
    if min(n0,n1)<5:
        return None
    d=np.zeros((ng,sa.shape[1]))
    np.add.at(d,h0,-sa*np.sqrt(n0/(n0-1)))
    np.add.at(d,h1, sb*np.sqrt(n1/(n1-1)))
    se=np.sqrt((d*d).sum(0))
    df=min(n0,n1)-1
    delta=fb[0]-fa[0]
    crit=student.ppf(.975,df)
    p=np.full(len(delta),np.nan)
    np.divide(np.abs(delta),se,out=p,where=se>0)
    p=2*student.sf(p,df)
    return se,delta-crit*se,delta+crit*se,p,df

def holm(p):
    p=np.asarray(p,float)
    # Preserve original twelve-test family even if a test is unavailable.
    idx=np.argsort(np.nan_to_num(p,nan=1.))
    result=np.full(len(p),np.nan)
    result[idx]=np.minimum(1.,np.maximum.accumulate(np.nan_to_num(p[idx],nan=1.)*np.arange(len(p),0,-1)))
    result[~np.isfinite(p)]=np.nan
    return result

def summarize(meta,a,b,wa,wb,x,X,Y,u,block,stage,gate,out):
    if min(wa.sum(),wb.sum())<=0:
        return
    wa,wb=wa/wa.sum(),wb/wb.sum()
    f0,f1=fit(X[a],Y[a],wa),fit(X[b],Y[b],wb)
    means=[wa@Y[a],wb@Y[b]]
    r0=f0[0] if f0 else np.full(Y.shape[1],np.nan)
    r1=f1[0] if f1 else np.full(Y.shape[1],np.nan)
    ci={}
    if gate and f0 is not None and f1 is not None:
        for name,g in (("block",block),("observer",u)):
            r=contrast_cluster(f0,f1,g[a],g[b])
            if r is not None:
                ci[name]=r+(holm(r[3]),)
    # Gate is only for matched inferential estimates; raw/eligible descriptive rows always retained.
    for j,(tr,lev) in enumerate((t,l) for t in TRAITS for l in LEVELS):
        row=dict(**meta,stage=stage,trait=tr,level=lev,
            reference_mean=float(means[0][j]),target_mean=float(means[1][j]),
            mean_difference=float(means[1][j]-means[0][j]),
            reference_bio4=float(r0[j]),target_bio4=float(r1[j]),bio4_difference=float(r1[j]-r0[j]),
            reference_condition=f0[3] if f0 else np.nan,target_condition=f1[3] if f1 else np.nan,
            status="matched_pointwise" if gate and f0 is not None and f1 is not None else
            ("rank_or_condition_failure" if f0 is None or f1 is None else "descriptive"))
        for name,(se,lo,hi,p,df,adj) in ci.items():
            row.update({name+"_se":float(se[j]),name+"_lower":float(lo[j]),name+"_upper":float(hi[j]),
                        name+"_p":float(p[j]),name+"_holm12":float(adj[j]),name+"_df":df})
        out["effects"].append(row)

def evaluate(sp,x,lat,local_month,Y,u,block,scopes,out):
    X=np.column_stack((np.ones(len(x)),x,np.abs(lat)/10,
                       np.sin(2*np.pi*local_month/12),np.cos(2*np.pi*local_month/12)))
    for comparison,(aa,bb) in scopes.items():
        a,b=np.flatnonzero(aa),np.flatnonzero(bb)
        assert len(np.intersect1d(a,b))==0
        for mode in ("record","observer"):
            base=dict(species=sp,comparison=comparison,weight=mode)
            if min(len(a),len(b))==0:
                for name,_,_ in SPECS:
                    out["support"].append(dict(**base,specification=name,status="empty_arm",
                        reference_total=len(a),target_total=len(b)))
                continue
            wa,wb=weight(u[a],mode),weight(u[b],mode)
            summarize(dict(**base,specification="raw"),a,b,wa,wb,x,X,Y,u,block,"raw",False,out)
            for name,cw,lw in SPECS:
                meta=dict(**base,specification=name)
                ca,cb,k=make_cells(x,lat,local_month,a,b,cw,lw)
                ha,hb,ma,mb,alpha,nb,ea,eb=balance_cells(ca,cb,u[a],u[b],wa,wb,k)
                ia,ib=info(u[a],block[a],ma,x[a]),info(u[b],block[b],mb,x[b])
                gate=(alpha>=.10 and min(ia["ess"],ib["ess"])>=100 and
                      min(ia["blocks"],ib["blocks"])>=10 and min(ia["block_ess"],ib["block_ess"])>=5)
                row=dict(**meta,status="support_pass" if gate else "insufficient_support",shared_mass=alpha,
                         eligible_bins=nb,reference_total=len(a),target_total=len(b),
                         reference_eligible_mass=ea,target_eligible_mass=eb,climate_bin_width=cw,latitude_bin_width=lw)
                for arm,s in (("reference",ia),("target",ib)):
                    row.update({arm+"_"+q:v for q,v in s.items()})
                if alpha>0:
                    for j,col in enumerate(AXES):
                        row["balance_"+col]=float(mb@x[b,j]-ma@x[a,j])
                    row["balance_abs_latitude"]=float(mb@np.abs(lat[b])-ma@np.abs(lat[a]))
                    m0=np.bincount(local_month[a],weights=ma,minlength=12)
                    m1=np.bincount(local_month[b],weights=mb,minlength=12)
                    np.testing.assert_allclose(m0,m1,atol=TOL)
                    row["month_TV"]=float(np.abs(m0-m1).sum()/2)
                out["support"].append(row)
                if gate:
                    summarize(meta,a,b,wa*ha,wb*hb,x,X,Y,u,block,"eligible_unbalanced",False,out)
                    summarize(meta,a,b,ma,mb,x,X,Y,u,block,"balanced",True,out)

def self_test():
    rng=np.random.default_rng(9911)
    n=960
    x=rng.normal(size=(n,5))
    lat=rng.uniform(30,60,n)
    mon=rng.integers(0,12,n)
    u=np.arange(2*n)
    # Two identical feature arrays, distinct observers; broad fixed overlap.
    a,b=np.arange(n),np.arange(n,2*n)
    xx=np.vstack((x,x));ll=np.r_[lat,lat];mm=np.r_[mon,mon]
    ca,cb,k=make_cells(xx,ll,mm,a,b,1,5)
    assert np.array_equal(ca,cb)
    # Independent exact toy shared strata: 40/20 counts on each side.
    c0=np.repeat([0,1], [40,20]);c1=np.repeat([0,1], [20,40])
    h0,h1,m0,m1,alpha,nb,_,_=balance_cells(c0,c1,np.arange(60),np.arange(60),np.ones(60)/60,np.ones(60)/60,2)
    assert h0.all() and h1.all() and nb==2
    np.testing.assert_allclose(alpha,2/3,atol=TOL)
    np.testing.assert_allclose(np.bincount(c0,weights=m0),[.5,.5],atol=TOL)
    c2=np.repeat(2,60)
    _,_,_,_,alpha,nb,_,_=balance_cells(c0,c2,np.arange(60),np.arange(60),np.ones(60)/60,np.ones(60)/60,3)
    assert alpha==0 and nb==0
    X=np.column_stack((np.ones(n),x,lat/10,np.sin(2*np.pi*mon/12),np.cos(2*np.pi*mon/12)))
    beta=rng.normal(size=(9,12))
    w=weight(u[:n],"observer")
    fa=fit(X,X@beta,w)
    np.testing.assert_allclose(fa[0],beta[3],atol=TOL)
    assert fit(np.column_stack((X,X[:,3])),X@beta,w) is None
    fb=fit(X,X@beta+rng.normal(size=(n,12)),w)
    res=contrast_cluster(fa,fb,np.arange(n)%20,np.arange(n)%20+20)
    assert res is not None and np.isfinite(res[0]).all()
    np.testing.assert_allclose(holm([.001,.01,.9]),[.003,.02,.9],atol=TOL)
    print("PASS source-free cell support, exact mass balance, slopes and cluster contrast",flush=True)

def main():
    self_test()
    from analysis.v5 import part2_global_bio4_direction as G
    A,N,T,F,R,S=G.A,G.N,G.T,G.F,G.R,G.S
    assert tuple(G.J.AXES)==AXES and tuple(G.TRAITS)==TRAITS
    assert hashlib.sha256(BENCH.read_bytes()).hexdigest()==BENCH_SHA
    with ZipFile(BENCH) as z:
        assert z.testzip() is None
        rec=json.load(z.open("receipt.json"));assert rec["source"]==161089 and rec["aggregate_only"]
        old=pd.read_csv(z.open("partial.csv"))
        tm=pd.read_csv(z.open("trait_mixture.csv"))
        sc=pd.read_csv(z.open("native_scale.csv"))
    filt='comparison=="introduced_vs_native" and background=="buffer200km" and adjustment=="raw" and scenario=="full"'
    old=old.query(filt).set_index(["species","weight","arm","trait","level"])
    tm=tm.query(filt).set_index(["species","weight","trait","level"])
    assert old.index.is_unique and tm.index.is_unique and len(old)==96 and len(tm)==48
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
    out={k:[] for k in ("support","effects","coverage","replay")}
    total=0
    for sp,g in wild.groupby("taxon_name",sort=True):
        env,_=N._background_species_audit(auth,land.dropna(subset=list(N.VARIABLES)),sp,land)
        sn,si,_,x0,x1=T.cohort(sp,g.sort_values("obs_id",kind="stable"),env,ref_ids)
        n,m=len(sn),len(si)
        assert (n,m)=={"Cirsium arvense":(45875,40577),"Cirsium vulgare":(30560,44077)}[sp]
        total+=n+m
        y0,y1=F.zscale(sn[R.cols()].to_numpy(float),si[R.cols()].to_numpy(float))
        y=np.vstack((y0,y1));x=np.vstack((x0,x1))
        cut=np.quantile(y0,[.2,.8],axis=0)
        Y=np.column_stack([v for j in range(3) for v in
                           (y[:,j],(y[:,j]<cut[0,j]),(y[:,j]>=cut[0,j])&(y[:,j]<=cut[1,j]),(y[:,j]>cut[1,j]))]).astype(float)
        frame=pd.concat((sn,si),ignore_index=True)
        assert np.isfinite(x).all() and np.isfinite(Y).all()
        native_raw=sn[list(AXES)].to_numpy(float)
        s=sc[sc.species==sp].set_index("variable").loc[list(AXES)]
        np.testing.assert_allclose(native_raw.mean(0),s.native_mean,atol=TOL,rtol=1e-10)
        np.testing.assert_allclose(native_raw.std(0),s.native_sd,atol=TOL,rtol=1e-10)
        np.testing.assert_allclose(x,(frame[list(AXES)].to_numpy(float)-native_raw.mean(0))/native_raw.std(0),atol=TOL)
        names,u=np.unique(frame.user_id.astype(str).to_numpy(),return_inverse=True)
        fold=np.array([S.M.fold(v) for v in names])[u]
        nat=np.arange(n+m)<n;intro=~nat
        # Replay all original full-cohort endpoints and five-variable partial coefficients.
        for mode in ("record","observer"):
            for arm,mask in (("reference",nat),("target",intro)):
                ww=weight(u[mask],mode);root=np.sqrt(ww)
                X=np.column_stack((np.ones(int(mask.sum())),x[mask]))
                b=np.linalg.lstsq(X*root[:,None],Y[mask]*root[:,None],rcond=None)[0]
                mean=ww@Y[mask]
                for j,(tr,lev) in enumerate((t,l) for t in TRAITS for l in LEVELS):
                    q=old.loc[sp,mode,arm,tr,lev]
                    expected=tm.loc[sp,mode,tr,lev]["NN" if arm=="reference" else "II"]
                    err=float(np.max(abs(b[:,j]-q[["intercept"]+list(AXES)].to_numpy(float))))
                    em=abs(float(mean[j])-float(expected))
                    assert max(err,em)<TOL,(sp,mode,arm,tr,lev,err,em)
                    out["replay"].append(dict(species=sp,weight=mode,arm=arm,trait=tr,level=lev,
                                              mean_error=em,coefficient_error=err))
        lat=frame.latitude.to_numpy(float);lon=frame.longitude.to_numpy(float)
        dt=pd.to_datetime(frame.observed_on,format="mixed",errors="coerce",utc=True)
        valid=dt.notna().to_numpy()&np.isfinite(lat)&np.isfinite(lon)&(abs(lat)<=90)&(abs(lon)<=180)
        month=dt.dt.month.fillna(1).to_numpy(int)-1
        local=(month+6*(lat<0))%12
        lat0=np.where(valid,lat,0.);lon0=np.where(valid,lon,0.)
        block=np.minimum(np.floor((lat0+90)/10).astype(int),17)*36+np.minimum(np.floor((lon0+180)/10).astype(int),35)
        ct=frame.tdwg1.astype(int).to_numpy()
        north=valid&(lat>0);south=valid&(lat<0)
        for arm,mask in (("reference",nat),("target",intro)):
            out["coverage"].append(dict(species=sp,arm=arm,records=int(mask.sum()),valid=int((mask&valid).sum()),
                north=int((mask&north).sum()),south=int((mask&south).sum()),equatorial=int((mask&valid&(lat==0)).sum()),
                europe_north=int((mask&north&(ct==1)).sum()),north_america_north=int((mask&north&(ct==7)).sum())))
        eu=nat&north&(ct==1)
        na=intro&north&(ct==7)
        scopes={"europe_native_vs_north_america_intro":(eu,na),
                "north_native_vs_north_intro":(nat&north,intro&north),
                "north_native_vs_south_intro":(nat&north,intro&south),
                "north_intro_vs_south_intro":(intro&north,intro&south),
                "europe_native_observer_split":(eu&(fold==0),eu&(fold==1))}
        evaluate(sp,x,lat0,local,Y,u,block,scopes,out)
        print(sp,"aggregate support and endpoint replay complete",flush=True)
    assert total==161089 and len(out["support"])==60 and len(out["coverage"])==4 and len(out["replay"])==96
    sizes={}
    for key,rows in out.items():
        d=pd.DataFrame(rows)
        assert not set(d)&{"obs_id","user_id","latitude","longitude","siteid","region3_code","pixel_id"}
        d.to_csv(OUT/(key+".csv"),index=False)
        sizes[key]=len(d)
    (OUT/"receipt.json").write_text(json.dumps(dict(status="COMPLETE",source=total,aggregate_only=True,
        rows=sizes,benchmark_sha256=BENCH_SHA,source_free_tests="PASS",matched_inference="conditional_pointwise",
        max_replay_error=max(max(r["mean_error"],r["coefficient_error"]) for r in out["replay"])),indent=2,allow_nan=False)+"\n")
    print(json.dumps(sizes),flush=True)

if __name__=="__main__":
    if "--self-test" in sys.argv:
        self_test()
    else:
        main()
