"""One fixed direct BIO4 slope contrast, exact original S2/PR273 weights."""
import hashlib,json,sys
from pathlib import Path
from zipfile import ZipFile
import numpy as np
import pandas as pd
from scipy import sparse
from scipy.sparse.linalg import lsmr
from scipy.stats import t as student
from analysis.v5 import part2_global_bio4_direction as B
J,H,A,C,G,D,S,T,R,F,N,U=B.J,B.H,B.A,B.C,B.G,B.D,B.S,B.T,B.R,B.F,B.N,B.U
Lattice,bounds,BASE,SHA,KEY,REPLAY,TOL=B.Lattice,B.bounds,B.BASE,B.SHA,B.KEY,B.REPLAY,B.TOL
OUT=A.ROOT/"part2_global_bio4_direct_inference"
PREV=A.ROOT/"private/pr273_reference.zip"
PREV_SHA="14f11ab12dbd3a71f9404bcdf359b016dc36a2ecdf5c3ef42d10846dd9e11f1b"
AX=tuple(J.AXES);BIO=AX.index("chelsa_bio04")
ENDPOINTS=[(t,l) for t in B.TRAITS for l in ("mean",)+B.LEVELS]
MODELS=("pooled","geo_calendar","geo_calendar_observer")

def indices(x):return np.unique(x,return_inverse=True)[1].reshape(-1)

def project(a,groups,w):
    # Same weighted projection and recursive singleton peeling as PR261.
    groups=[indices(g) for g in groups]
    keep=np.ones(len(w),bool);rounds=0
    while keep.any():
        ix=np.flatnonzero(keep);drop=np.zeros(len(ix),bool)
        for g in groups:
            count=np.bincount(g[ix],minlength=int(g.max())+1)
            drop|=count[g[ix]]==1
        if not drop.any():break
        keep[ix[drop]]=False;rounds+=1
    ix=np.flatnonzero(keep);z=np.zeros_like(a)
    info=dict(effective_rows=len(ix),singleton_zero_rows=int((~keep).sum()),peeling_rounds=rounds)
    if not len(ix):return None,keep,dict(**info,fit_status="all_singletons")
    root=np.sqrt(w[ix]);gi=[indices(g[ix]) for g in groups]
    sizes=[int(g.max())+1 for g in gi];offset=np.r_[0,np.cumsum(sizes)]
    cols=np.concatenate([g+offset[j] for j,g in enumerate(gi)])
    rows=np.tile(np.arange(len(ix)),len(gi))
    X=sparse.csr_matrix((np.tile(root,len(gi)),(rows,cols)),shape=(len(ix),int(offset[-1])))
    scale=np.sqrt(np.asarray(X.power(2).sum(axis=0)).ravel())
    assert (scale>0).all()
    X=(X@sparse.diags(1/scale)).tocsr()
    maxit=0;maxerr=0.
    def error(v):
        return max(float(np.max(abs(np.bincount(g,weights=w[ix]*v)/np.bincount(g,weights=w[ix])))) for g in gi)
    for j in range(a.shape[1]):
        res=root*a[ix,j]
        for _ in range(3):
            f=lsmr(X,res,atol=1e-13,btol=1e-13,conlim=1e14,maxiter=20000)
            maxit=max(maxit,int(f[2]));res-=X@f[0]
            e=error(res/root)
            if e<1e-8:break
        if not np.isfinite(e) or e>=1e-8:
            return None,keep,dict(**info,fit_status="orthogonality_failed",iterations=maxit,orthogonality=e)
        z[ix,j]=res/root;maxerr=max(maxerr,e)
    for g in groups:
        den=np.bincount(g,weights=w)
        for j in range(a.shape[1]):
            v=np.bincount(g,weights=w*z[:,j]);maxerr=max(maxerr,float(np.max(abs(v[den>0]/den[den>0]))))
    assert maxerr<1e-8
    return z,keep,dict(**info,fit_status="complete",iterations=maxit,orthogonality=maxerr)

def block(frame,deg):
    lat=np.clip(np.floor((frame.latitude.to_numpy(float)+90)/deg),0,180/deg-1).astype(int)
    lon=np.floor(((frame.longitude.to_numpy(float)+180)%360)/deg).astype(int)
    return lat*int(360/deg)+lon

def meta_arrays(frame,user):
    date=pd.to_datetime(frame.observed_on,format="mixed",errors="coerce",utc=True)
    assert date.notna().all()
    return block(frame,5),block(frame,20),date.dt.year.to_numpy(int)*12+date.dt.month.to_numpy(int)-1,user

def fit(a,frame,user,model):
    use=a["w"]>0
    x=a["all_x"][use];w=a["w"][use].copy();w/=w.mean()
    Y=np.column_stack([v[2] for v in B.endpoints(a)])[use]
    site,bl,calendar,u=[v[use] for v in meta_arrays(frame,user)]
    if model=="pooled":
        X=np.column_stack((np.ones(len(w)),x));Z=Y;active=np.ones(len(w),bool);j=BIO+1
        info=dict(effective_rows=len(w),singleton_zero_rows=0,peeling_rounds=0,fit_status="complete",iterations=0,orthogonality=0.)
    else:
        groups=[site,calendar]+([u] if model=="geo_calendar_observer" else [])
        z,active,info=project(np.column_stack((x,Y)),groups,w)
        if z is None:return None,dict(**info,positive_records=len(w))
        X=z[:,:5];Z=z[:,5:];j=BIO
    gram=X.T@(w[:,None]*X);rank=int(np.linalg.matrix_rank(gram));cond=float(np.linalg.cond(gram))
    info.update(positive_records=len(w),rank=rank,condition=cond)
    if rank<X.shape[1] or not np.isfinite(cond) or cond>1e12:
        info["fit_status"]="rank_or_condition_gate";return None,info
    inv=np.linalg.inv(gram);beta=inv@(X.T@(w[:,None]*Z));res=Z-X@beta
    score=(w*(X@inv)[:,j])[:,None]*res
    np.testing.assert_allclose(X.T@(w[:,None]*res),0,atol=1e-6,rtol=0)
    np.testing.assert_allclose(beta[j].reshape(3,4)[:,1:].sum(1),0,atol=TOL)
    return (beta,score,bl,u,active,j),info

def cluster(s,g):
    g=indices(g)
    return np.array([np.sum(np.bincount(g,weights=s[:,j])**2) for j in range(s.shape[1])])

def emit(meta,b,s,bl,u,active):
    nb=len(np.unique(bl[active]));nu=len(np.unique(u[active]))
    v1=cluster(s,bl);v2=cluster(s,u)
    ij=np.unique(np.column_stack((bl,u)),axis=0,return_inverse=True)[1].reshape(-1)
    vt=v1+v2-cluster(s,ij)
    ans=[]
    for j,(t,l) in enumerate(ENDPOINTS):
        row=dict(**meta,trait=t,level=l,beta=float(b[j]),blocks=nb,observers=nu)
        for k,v,df in (("block",v1,nb-1),("observer",v2,nu-1),("two_way",vt,min(nb,nu)-1)):
            se=float(np.sqrt(v[j])) if v[j]>0 and df>=7 else np.nan
            q=student.ppf(.975,df) if df>=7 else np.nan
            row.update({k+"_variance":float(v[j]),k+"_se":se,k+"_lower":b[j]-q*se,k+"_upper":b[j]+q*se,
                        k+"_p":2*student.sf(abs(b[j]/se),df) if np.isfinite(se) else np.nan})
        ans.append(row)
    return ans

def load_prior():
    assert hashlib.sha256(PREV.read_bytes()).hexdigest()==PREV_SHA
    with ZipFile(PREV) as z:
        assert z.testzip() is None
        r=json.loads(z.read("receipt.json"));assert r["source"]==161089 and r["status"]=="COMPLETE"
        d=pd.read_csv(z.open("partial.csv"),dtype={"region":str,"continent":str})
    d=d[(d.comparison=="introduced_vs_native")&(d.scenario=="full")]
    k=KEY+["adjustment","arm","trait","level"]
    assert len(d)==384 and not d.duplicated(k).any()
    return d.set_index(k)

def infer(L0,L1,x0,x1,y0,y1,u0,u1,r10,r11,r30,r31,B0,B1,cut,meta,out,frame0,frame1,prior):
    _,_,f0,f1=D.analog(B0,B1)
    for adj,fs in (("raw",(np.ones(L0.shape),np.ones(L1.shape))),("common_availability",(f0,f1))):
        arms=[B.full_arm(L,f,x,y,cut,r1,r3) for L,f,x,y,r1,r3 in zip((L0,L1),fs,(x0,x1),(y0,y1),(r10,r11),(r30,r31))]
        for model in MODELS:
            got=[]
            for arm,a,frame,user in zip(("reference","target"),arms,(frame0,frame1),(u0,u1)):
                k=dict(**meta,adjustment=adj,model=model,arm=arm,records=len(frame))
                f,info=fit(a,frame,user,model)
                out["fits"].append(dict(**k,**info))
                if f is None:got.append(None);continue
                beta,score,bl,u,active,j=f
                if model=="pooled":
                    q=prior.loc[[tuple(k[v] for v in KEY+["adjustment","arm"])+(t,l) for t,l in ENDPOINTS]]
                    old=q[["intercept"]+list(AX)].to_numpy(float).T
                    err=float(np.max(abs(beta-old)));assert err<TOL
                    out["replay"].append(dict(**k,max_abs_error=err))
                out["coefficients"].extend(emit(k,beta[j],score,bl,u,active));got.append(f)
            if all(v is not None for v in got):
                a,b=got
                k=dict(**meta,adjustment=adj,model=model,arm="target_minus_reference")
                out["contrasts"].extend(emit(k,b[0][b[-1]]-a[0][a[-1]],np.vstack((-a[1],b[1])),
                    np.r_[a[2],b[2]],np.r_[a[3],b[3]],np.r_[a[4],b[4]]))

def self_test():
    rng=np.random.default_rng(61211);n=500
    g=rng.integers(0,10,n);h=rng.integers(0,12,n);u=rng.integers(0,60,n)
    x=rng.normal(size=(n,5));b=rng.normal(size=(5,3));w=rng.uniform(.2,2,n)
    y=x@b+rng.normal(size=(10,3))[g]+rng.normal(size=(12,3))[h]+rng.normal(size=(60,3))[u]
    a=np.column_stack((x,y));z,active,info=project(a,[g,h,u],w);assert z is not None
    X=np.column_stack([np.eye(int(v.max())+1)[v] for v in (g,h,u)])
    dense=a-X@np.linalg.lstsq(X*np.sqrt(w)[:,None],a*np.sqrt(w)[:,None],rcond=None)[0]
    np.testing.assert_allclose(z,dense,atol=1e-7)
    np.testing.assert_allclose(np.linalg.lstsq(z[:,:5]*np.sqrt(w)[:,None],z[:,5:]*np.sqrt(w)[:,None],rcond=None)[0],b,atol=1e-8)
    s=rng.normal(size=(n,12));np.testing.assert_allclose(cluster(s,g),np.sum(np.stack([s[g==j].sum(0) for j in np.unique(g)])**2,axis=0),atol=1e-9)
    print("PASS exact weighted FE projection and cluster score identities",flush=True)

def compare(meta,n,i,e,x,y,user,bn,bi,wn,wi,reference,out,replays,cut,r1,r3,frame,prior):
    for bg in D.BACKGROUNDS:
        nbg=D.buffer(bn,wn) if bg=="buffer200km" else bn
        ibg=D.buffer(bi,wi) if bg=="buffer200km" else bi
        p=nbg[["pc0","pc1","pc2"]].to_numpy(float)
        q=ibg[["pc0","pc1","pc2"]].to_numpy(float)
        extent=bounds(np.vstack((e[n],e[i],p,q)))
        B0=Lattice(p,nbg._area_weight.to_numpy(float),extent).p
        B1=Lattice(q,ibg._area_weight.to_numpy(float),extent).p
        for mode in U.MODES:
            row=dict(**meta,background=bg,weight=mode)
            old=reference.loc[tuple(row[k] for k in KEY)]
            assert old.status=="descriptive"
            assert (len(n),len(i),len(nbg),len(ibg))==tuple(int(old[k]) for k in ("reference_records","target_records","reference_background_points","target_background_points"))
            L0=Lattice(e[n],G.weight(user[n],mode),extent)
            L1=Lattice(e[i],G.weight(user[i],mode),extent)
            r=D.core(L0,L1,y[n],y[i],user[n],user[i],B0,B1,row)
            assert r["status"]=="descriptive"
            err=max(abs(float(r[k])-float(old[k])) for k in REPLAY);assert err<TOL
            replays.append(dict(**row,max_abs_D1_replay_error=err,**{k:r[k] for k in REPLAY}))
            infer(L0,L1,x[n],x[i],y[n],y[i],user[n],user[i],r1[n],r1[i],r3[n],r3[i],B0,B1,cut,row,out,frame.iloc[n],frame.iloc[i],prior)
            del L0,L1
        del B0,B1


def species(sp,sn,si,x,t,env,wild,reference,out,replays,prior):
    n,m=len(sn),len(si)
    a,b=F.zscale(sn[R.cols()].to_numpy(float),si[R.cols()].to_numpy(float))
    y=np.vstack((a,b));cut=np.quantile(y[:n],[.2,.8],axis=0)
    e,env=D.scale_annual(sn,si,env,x,t)
    v,sd,eigen,frac,b=J.pca(x)
    xx=np.vstack((x,t))
    raw=sn[list(J.AXES)].to_numpy(float);mu=raw.mean(0);scale=raw.std(0)
    np.testing.assert_allclose(xx,(pd.concat((sn,si))[list(J.AXES)].to_numpy(float)-mu)/scale,atol=TOL,rtol=0)
    np.testing.assert_allclose(xx@b[:3].T,e,atol=TOL,rtol=0)
    frame=pd.concat((sn,si),ignore_index=True)
    names,user=np.unique(frame.user_id.astype(str).to_numpy(),return_inverse=True)
    fold=np.array([S.M.fold(v) for v in names])[user]
    assert frame[["tdwg1","tdwg_level3_code"]].notna().all().all()
    r1=frame.tdwg1.astype(int).astype(str).to_numpy();r3=frame.tdwg_level3_code.astype(str).to_numpy()
    H.geocodes(r1,r3)
    ni=np.arange(n);ii=np.arange(n,n+m)
    bn=env[env._range.eq("native")];bi=env[env._range.eq("introduced")]
    wn=wild[wild.range_state.eq("native")];wi=wild[wild.range_state.eq("introduced")]
    meta=dict(species=sp,comparison="introduced_vs_native",scale="all",region="all",continent="all")
    compare(meta,ni,ii,e,xx,y,user,bn,bi,wn,wi,reference,out,replays,cut,r1,r3,frame,prior)
    print(sp,"direct BIO4 contrasts complete",flush=True)

def main():
    self_test()
    OUT.mkdir(parents=True,exist_ok=False);T.OUT=OUT
    assert hashlib.sha256(BASE.read_bytes()).hexdigest()==SHA
    with ZipFile(BASE) as z:
        assert z.testzip() is None
        r=json.load(z.open("receipt.json"))
        old=pd.read_csv(z.open("comparisons.csv"),dtype={"region":str,"continent":str})
    assert r["cohort"]==161089 and len(old)==1188
    assert not old.duplicated(KEY).any()
    ref=old[old.scale.eq("all")].set_index(KEY)
    assert len(ref)==16 and ref.status.eq("descriptive").all()
    prior=load_prior()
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
    total=0;out={k:[] for k in ("fits","replay","coefficients","contrasts")};replays=[]
    for sp,g in wild.groupby("taxon_name",sort=True):
        env,_=N._background_species_audit(auth,land.dropna(subset=list(N.VARIABLES)),sp,land)
        sn,si,_,x,t=T.cohort(sp,g.sort_values("obs_id",kind="stable"),env,ref_ids)
        assert (len(sn),len(si))=={"Cirsium arvense":(45875,40577),"Cirsium vulgare":(30560,44077)}[sp]
        total+=len(sn)+len(si)
        species(sp,sn,si,x,t,env,g,ref,out,replays,prior)
    assert total==161089 and len(replays)==8 and len(out["fits"])==96 and len(out["replay"])==32
    tabs={k:pd.DataFrame(v) for k,v in out.items()};tabs["D1_replay"]=pd.DataFrame(replays)
    d=tabs["contrasts"];d["holm24"]=np.nan
    for _,g in d.groupby(["background","weight","adjustment","model"]):
        q=g.two_way_p.dropna().sort_values();assert len(q)<=24
        d.loc[q.index,"holm24"]=np.minimum(1,np.maximum.accumulate(q.to_numpy()*(24-np.arange(len(q)))))
    for name,d in tabs.items():
        assert not set(d)&{"obs_id","user_id","latitude","longitude","observed_on"}
        d.to_csv(OUT/(name+".csv"),index=False)
    r=dict(status="COMPLETE",source=total,rows={k:len(v) for k,v in tabs.items()},
        fit_status=tabs["fits"].fit_status.value_counts().to_dict(),max_pooled_replay=float(tabs["replay"].max_abs_error.max()),
        source_sha=PREV_SHA,aggregate_only=True,no_regional_eligibility_filter=True,causal_selection=False)
    (OUT/"receipt.json").write_text(json.dumps(r,indent=2,allow_nan=False)+"\n")
    print(json.dumps(r,indent=2),flush=True)
    print(tabs["contrasts"].query('species=="Cirsium vulgare" and trait=="chroma" and level=="mean" and adjustment=="common_availability"').to_string(index=False),flush=True)

if __name__=="__main__":
    if "--self-test" in sys.argv:self_test()
    else:main()
