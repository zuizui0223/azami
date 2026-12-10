"""V19 ecological bridge: native-only transfer and observer-held-out R4.
Do not refit introduced mean models. Two distinct evidence targets:
(1) native climate information transferable to introduced photos;
(2) local density redistribution/dependence generalizes across observers.
No new p-values. Same verified S2 cohort, climate labels and local support.
"""
from pathlib import Path
import hashlib,json,sys
import numpy as np
import pandas as pd
from scipy import sparse
from scipy.sparse.linalg import lsmr
from scipy.spatial.distance import cdist
from scipy.special import logsumexp,ndtri
from scipy.stats import chi2
from analysis.v5 import v19_continuous_probability_part2 as P
from analysis.v5 import phenotype_probability_field as W
from analysis.v5 import phenotype_joint_dependence_field as J

F,R,D,A,N=P.F,P.R,P.D,P.A,P.N
OUT=A.ROOT/"v19_ecological_bridge"
SEED=20261209
MODELS=("constant","climate","space","space_climate")
BOOT=399
MIN_USERS=8 # per stratum, class and observer fold; fixed support guard
SHRINK=.1
H=P.H

def geo(f):return f[["latitude","longitude"]].to_numpy(float)

def basis(f):
    s=geo(f)
    return sparse.hstack([.8*W.field(s),.8*J.fine_field(s)],format="csr")

def design(x,z,train,model):
    # Scale climate from the native training fold only.
    cx=x[train].mean(0);sx=x[train].std(0)
    assert np.all(sx>1e-9)
    parts=[sparse.csr_matrix(np.full((len(x),1),4.))]
    if model in ("space","space_climate"):parts.append(z)
    if model in ("climate","space_climate"):parts.append(sparse.csr_matrix((x-cx)/sx))
    return sparse.hstack(parts,format="csr")

def fit(x,y):
    x=x.astype(float).tocsr();n,p=x.shape
    inv=1/np.sqrt(1+np.asarray(x.power(2).sum(0)).ravel())
    aa=sparse.vstack([x.multiply(inv),sparse.diags(inv)],format="csr")
    coef=np.empty((p,3));gap=0.
    for j in range(3):
        co=lsmr(aa,np.r_[y[:,j],np.zeros(p)],atol=1e-9,btol=1e-9,maxiter=1600)[0]*inv
        grad=x.T@(x@co-y[:,j])+co
        gap+=float(grad@grad/(2*n));coef[:,j]=co
    if not np.isfinite(gap) or gap>1e-4:raise RuntimeError("NATIVE_MEAN_CERTIFICATE_FAILED "+str(gap))
    return coef,gap

def covariance(e):
    c=e.T@e/len(e)
    if not np.isfinite(c).all() or np.linalg.eigvalsh(c)[0]<=1e-8:raise RuntimeError("INVALID_COVARIANCE")
    return c

def score(y,mu,c,q20):
    e=y-mu;l=np.linalg.cholesky(c)
    u=np.linalg.solve(l,e.T).T
    from scipy.special import ndtr
    k=NAMES.index("chroma")
    low=ndtr((q20-mu[:,k])/np.sqrt(c[k,k]))
    return dict(logscore=.5*(3*np.log(2*np.pi)+2*np.log(np.diag(l)).sum()+(u*u).sum(1)),
                mse=(e*e).mean(1),joint90=((u*u).sum(1)<=chi2.ppf(.90,3)).astype(float),
                low_chroma_probability=low,low_chroma_observed=(y[:,k]<q20).astype(float),
                low_chroma_brier=(low-(y[:,k]<q20))**2,
                low_chroma_calibration_error=low-(y[:,k]<q20))

NAMES=P.NAMES

def estimate(v,blocks,w,seed):
    v=np.asarray(v,float);w=np.asarray(w,float)
    ids,idx=np.unique(blocks,return_inverse=True)
    den=np.bincount(idx,weights=w);num=np.bincount(idx,weights=w*v)
    pt=float(num.sum()/den.sum())
    if len(ids)<8:return dict(estimate=pt,lo=np.nan,hi=np.nan,blocks=len(ids),records=len(v))
    ww=np.random.default_rng(seed).multinomial(len(ids),np.ones(len(ids))/len(ids),size=BOOT)
    vals=(ww@num)/(ww@den);lo,hi=np.quantile(vals,[.025,.975])
    return dict(estimate=pt,lo=lo,hi=hi,blocks=len(ids),records=len(v))

def scores_for(sp,scope,vals,mask,blocks,weights,rows,seed):
    if mask.sum()<20:return
    b=blocks[mask]
    for name,w in weights.items():
        for m in MODELS:
            for metric,v in vals[m].items():
                rows.append(dict(species=sp,scope=scope,weight=name,model=m,metric=metric,
                                 **estimate(v[mask],b,w[mask],seed)))
        for m0,m1 in (("constant","climate"),("space","space_climate")):
            for metric in ("logscore","mse","low_chroma_brier"):
                rows.append(dict(species=sp,scope=scope,weight=name,model=m0+"_minus_"+m1,metric=metric,
                    **estimate((vals[m0][metric]-vals[m1][metric])[mask],b,w[mask],seed)))

def transfer(sp,sn,si,lab,ca,cb,ta,tb,out,seed):
    # Native reference units are fixed descriptive scales; climate centering
    # and native-low threshold for each validation fold use only training.
    x=np.vstack([ca,cb]);y=np.vstack([ta,tb]);n=len(ta);z=basis(pd.concat([sn,si],ignore_index=True))
    nat=np.arange(len(x))<n
    f=W.folds(geo(sn));fold=np.r_[f,np.full(len(si),-1)]
    native_scores={m:{} for m in MODELS};introduced_scores={}
    support_native=np.zeros(n,bool)
    cert=[]
    for k in range(3):
        te=fold==k;tr=nat&~te
        support_native[te[:n]]=D.analogue(x[te],x[tr])
        q20=np.quantile(y[tr,NAMES.index("chroma")],.2)
        for m in MODELS:
            residual=[]
            for j in range(3):
                if j==k:continue
                it=tr&(fold!=j);iv=fold==j
                xx=design(x,z,it,m);b,gap=fit(xx[it],y[it])
                residual.append(y[iv]-xx[iv]@b)
                cert.append(dict(species=sp,model=m,outer=k,inner=j,gap=gap))
            cov=covariance(np.vstack(residual))
            xx=design(x,z,tr,m);b,gap=fit(xx[tr],y[tr])
            cert.append(dict(species=sp,model=m,outer=k,inner=-1,gap=gap))
            mu=xx[te]@b
            sc=score(y[te],mu,cov,q20)
            for a,v in sc.items():
                if a not in native_scores[m]:native_scores[m][a]=np.empty(n)
                native_scores[m][a][te[:n]]=v
    # Fit all native records; estimate predictive covariance from the
    # independently cross-predicted native folds, never introduced outcomes.
    q20=np.quantile(ta[:,NAMES.index("chroma")],.2)
    for m in MODELS:
        residual=[]
        for k in range(3):
            te=fold==k;tr=nat&~te
            xx=design(x,z,tr,m);b,gap=fit(xx[tr],y[tr])
            residual.append(y[te]-xx[te]@b)
            cert.append(dict(species=sp,model=m,outer=-1,inner=k,gap=gap))
        cov=covariance(np.vstack(residual))
        xx=design(x,z,nat,m);b,gap=fit(xx[nat],y[nat])
        cert.append(dict(species=sp,model=m,outer=-1,inner=-1,gap=gap))
        introduced_scores[m]=score(tb,xx[~nat]@b,cov,q20)
    out["fit_certificates"].extend(cert)
    for scope,mask in (("native_holdout_all",np.ones(n,bool)),("native_holdout_shared_climate",support_native),
                       ("native_holdout_extrapolation",~support_native)):
        scores_for(sp,scope,native_scores,mask,R.block(sn),{"records":np.ones(n)},out["transfer"],seed)
    shared=D.analogue(cb,ca)
    for scope,mask in (("introduced_all",np.ones(len(tb),bool)),("introduced_analogous",lab==0),
                       ("introduced_novel",lab==1),("introduced_shared_climate",shared),
                       ("introduced_extrapolation",~shared),
                       ("introduced_novel_shared_climate",(lab==1)&shared),
                       ("introduced_novel_extrapolation",(lab==1)&~shared)):
        out["coverage"].append(dict(species=sp,analysis="transfer",scope=scope,records=int(mask.sum()),
                                    blocks=len(np.unique(R.block(si)[mask]))))
        scores_for(sp,scope,introduced_scores,mask,R.block(si),{"records":np.ones(len(tb))},out["transfer"],seed)
    # Local R4 probability difference under the same geography and observer
    # weighting. Native predictions describe association, not causal selection.
    f0,ll,g,keep=P.local_design(si,lab)
    if min((ll==0).sum(),(ll==1).sum())<20:return
    ids=np.unique(g)
    for mode in ("equal_stratum","equal_stratum_observer"):
        for m in MODELS:
            sc=introduced_scores[m]
            pred=sc["low_chroma_probability"][keep]
            obs=sc["low_chroma_observed"][keep]
            for stat,v in (("predicted",pred),("observed",obs),("observed_minus_predicted",obs-pred)):
                vals=[];bl=[]
                for s in ids:
                    a=[]
                    for k in (0,1):
                        ix=(g==s)&(ll==k);ww=np.ones(ix.sum())
                        if mode.endswith("observer"):
                            _,j,c=np.unique(f0.user_id.to_numpy()[ix],return_inverse=True,return_counts=True)
                            ww=1/c[j]
                        a.append(np.average(v[ix],weights=ww))
                    vals.append(a[1]-a[0]);bl.append(R.block(f0)[g==s][0])
                out["low_chroma_transfer"].append(dict(species=sp,weight=mode,model=m,metric=stat,
                     strata=len(ids),**estimate(vals,np.array(bl),np.ones(len(vals)),seed)))
    print("native transfer complete",sp,flush=True)

def obs_fold(users):
    # Globally consistent observer split; never use labels/traits for assignment.
    return np.array([int.from_bytes(hashlib.sha256((str(u)+"|V19-20261209").encode()).digest()[:8],"little")%2
                     for u in users],int)

def weights(users):
    _,i,c=np.unique(users,return_inverse=True,return_counts=True)
    w=1/c[i]
    return w/w.sum()

def logdens(q,x,w,joint):
    a=np.empty(len(q));lw=np.log(w);c=-np.log(H*np.sqrt(2*np.pi))
    for j in range(0,len(q),256):
        z=q[j:j+256]
        if joint:
            a[j:j+len(z)]=logsumexp(-cdist(z,x,"sqeuclidean")/(2*H*H)+lw,axis=1)+3*c
        else:
            a[j:j+len(z)]=sum(logsumexp(-(z[:,k,None]-x[None,:,k])**2/(2*H*H)+lw,axis=1)+c for k in range(3))
    return a

def rankmap(x,q,w):
    # Training weighted mid-ECDF, bounded at 1/(2 n_eff+2).
    z=np.empty_like(q,float);eps=.5/(1/(w@w)+1)
    for j in range(3):
        ux,inv=np.unique(x[:,j],return_inverse=True)
        mass=np.bincount(inv,weights=w)
        mid=np.cumsum(mass)-mass/2
        z[:,j]=ndtri(np.clip(np.interp(q[:,j],ux,mid,left=0.,right=1.),eps,1-eps))
    return z

def corr(z,w):
    a=z-w@z;c=a.T@(a*w[:,None]);s=np.sqrt(np.diag(c))
    if np.any(s<1e-8):return None
    return (1-SHRINK)*c/s[:,None]/s[None,:]+SHRINK*np.eye(3)

def copula_loss(z,r):
    l=np.linalg.cholesky(r);u=np.linalg.solve(l,z.T).T
    return np.log(np.diag(l)).sum()+.5*((u*u).sum(1)-(z*z).sum(1))

def local_validation(sp,si,lab,tb,out,seed):
    f,ll,g,keep=P.local_design(si,lab);z=tb[keep]
    users=f.user_id.to_numpy();fold=obs_fold(users);bl=R.block(f)
    rows=[];coverage=[];coprows=[]
    for s in np.unique(g):
        ix=(g==s)
        counts=np.array([[len(np.unique(users[ix&(ll==k)&(fold==h)])) for h in range(2)] for k in (0,1)])
        if counts.min()<MIN_USERS:continue
        pieces=[];copieces=[]
        for h in range(2):
            train=[ix&(ll==k)&(fold!=h) for k in (0,1)]
            test=[ix&(ll==k)&(fold==h) for k in (0,1)]
            assert not set(users[np.logical_or(*train)])&set(users[np.logical_or(*test)])
            ww=[weights(users[a]) for a in train]
            rs=[corr(rankmap(z[a],z[a],w),w) for a,w in zip(train,ww)]
            for k in (0,1):
                q=z[test[k]];tw=weights(users[test[k]])
                rec={}
                for name,joint in (("joint",True),("independent",False)):
                    lp=np.column_stack([logdens(q,z[a],w,joint) for a,w in zip(train,ww)])
                    loss=logsumexp(lp,axis=1)-lp[:,k]
                    rec[name]=float(tw@loss)
                rec["constant"]=np.log(2.)
                pieces.append(rec)
                if all(r is not None for r in rs):
                    zz=rankmap(z[train[k]],q,ww[k])
                    common=(rs[0]+rs[1])/2
                    # Both models use the identical true-class rank transform;
                    # comparison is a conditional copula score, not classifier.
                    copieces.append(float(tw@(copula_loss(zz,common)-copula_loss(zz,rs[k]))))
        assert len(pieces)==4
        base={k:float(np.mean([v[k] for v in pieces])) for k in pieces[0]}
        base.update(constant_minus_joint=base["constant"]-base["joint"],
                    constant_minus_independent=base["constant"]-base["independent"],
                    independent_minus_joint=base["independent"]-base["joint"])
        rows.append((int(bl[ix][0]),base))
        if len(copieces)==4:coprows.append((int(bl[ix][0]),float(np.mean(copieces))))
        coverage.append(int(counts.min()))
    out["coverage"].append(dict(species=sp,analysis="R4_observer_holdout",scope="all",
       records=len(f),blocks=len(set(a for a,_ in rows)),strata=len(rows),
       candidate_strata=len(np.unique(g)),min_observers_class_fold=min(coverage) if coverage else 0))
    if rows:
        for k in rows[0][1]:
            v=np.array([r[k] for _,r in rows]);b=np.array([a for a,_ in rows])
            out["r4_observer_validation"].append(dict(species=sp,metric=k,strata=len(rows),
                         **estimate(v,b,np.ones(len(v)),seed)))
    if coprows:
        v=np.array([r for _,r in coprows]);b=np.array([a for a,_ in coprows])
        out["r4_observer_validation"].append(dict(species=sp,metric="shared_minus_class_specific_copula_loss",
                    strata=len(coprows),**estimate(v,b,np.ones(len(v)),seed)))
    print("observer held-out R4 complete",sp,"strata",len(rows),"copula strata",len(coprows),flush=True)

def species(sp,f,env,ref_ids,out,i):
    cf=f.dropna(subset=list(A.AXES))
    sn0,si0=[cf.loc[cf.range_state==k] for k in A.RANGES]
    en=env[env._range=="native"];ei=env[env._range=="introduced"]
    rn,ri=[cf.loc[(cf.range_state==k)&cf.obs_id.isin(ref_ids)] for k in A.RANGES]
    tr,edges,on,oi=N._pca_env_2d(en,ei,rn,ri,return_grid=True)
    np.testing.assert_allclose(1-abs(on-oi).sum()/2,F.OLD_D[sp],atol=1e-5)
    nat,inv=F.raw_pca(tr,edges,en,ei,sn0,si0)["records"]
    sn,si=[R.eligible(f.loc[f.range_state==k]) for k in A.RANGES]
    assert (len(sn),len(si))==F.COUNTS[sp]
    lab=F.labels(si,tr,edges,nat,inv,"core95")
    assert tuple(int((lab==k).sum()) for k in (0,1,-1))==P.P.EXPECTED[sp]
    ta,tb=F.zscale(sn[R.cols()].to_numpy(float),si[R.cols()].to_numpy(float))
    ca,cb=F.zscale(sn[list(A.AXES)].to_numpy(float),si[list(A.AXES)].to_numpy(float))
    transfer(sp,sn,si,lab,ca,cb,ta,tb,out,SEED+i)
    local_validation(sp,si,lab,tb,out,SEED+i+100)

def self_test():
    rng=np.random.default_rng(78);x=rng.normal(size=(100,4));y=rng.normal(size=(100,3))
    z=sparse.csr_matrix(x);b,g=fit(z,y)
    np.testing.assert_allclose(b,np.linalg.solve(x.T@x+np.eye(4),x.T@y),atol=1e-6)
    w=np.ones(len(y))/len(y)
    zz=rankmap(y,y,w);r=corr(zz,w)
    assert np.linalg.eigvalsh(r)[0]>0
    np.testing.assert_allclose(copula_loss(zz,np.eye(3)),0,atol=1e-12)
    q=y[:10];a=logdens(q,y,w,True);bb=logdens(q,y,w,False)
    assert np.isfinite(a).all() and np.isfinite(bb).all()
    lp=np.column_stack([a,a])
    np.testing.assert_allclose(logsumexp(lp,axis=1)-lp[:,0],np.log(2))
    f=obs_fold(np.array(["a","b","a","b"]));assert f[0]==f[2] and f[1]==f[3]
    # Confirm common-correlation model loses to correct class-specific copula
    # on independently drawn Gaussian rank-scale samples.
    ca=np.array([[1,.8,0],[.8,1,0],[0,0,1]])
    cb=np.array([[1,-.8,0],[-.8,1,0],[0,0,1]])
    ra=rng.multivariate_normal(np.zeros(3),ca,6000);rb=rng.multivariate_normal(np.zeros(3),cb,6000)
    assert np.mean(copula_loss(ra,np.eye(3))-copula_loss(ra,ca))>.3
    assert np.mean(copula_loss(rb,np.eye(3))-copula_loss(rb,cb))>.3
    print("PASS ridge certificate, observer disjoint labels, KDE scores, rank map and copula signal checks",flush=True)

def main():
    OUT.mkdir(parents=True,exist_ok=True)
    auth=A.authority_source((A.ROOT/"private/authority350.zip").read_bytes())
    wild=pd.read_csv(A.ROOT/"private/focal_wild.csv.gz",dtype={"obs_id":str,"user_id":str},low_memory=False)
    assert len(wild)==297622 and wild.obs_id.is_unique and wild.user_id.notna().all()
    wild["_cell"]=A.angular_cells(wild.latitude,wild.longitude)
    ref_ids=wild.sort_values("obs_id").drop_duplicates(["taxon_name","range_state","_cell","user_id"]).obs_id
    assert len(ref_ids)==144178
    land=A.background_mesh(auth)
    wild,land,_=A.apply_original_five_CHELSA(wild,land,source_meta=Path("analysis/v4/environment_source_metadata.json"),work=A.ROOT/"private/rasters")
    measured=A.load_three_axis(A.ROOT/"private/original-measured.csv.gz")
    wild=wild.drop(columns=[c for c in measured if c!="obs_id"],errors="ignore").merge(measured,on="obs_id",how="left",validate="one_to_one")
    out={k:[] for k in ("transfer","low_chroma_transfer","r4_observer_validation","coverage","fit_certificates")}
    for i,(sp,f) in enumerate(wild.groupby("taxon_name",sort=True)):
        env,_=N._background_species_audit(auth,land.dropna(subset=list(N.VARIABLES)),sp,land)
        species(sp,f.sort_values("obs_id",kind="stable"),env,ref_ids,out,i)
    for name,rows in out.items():
        df=pd.DataFrame(rows);assert not set(df)&{"obs_id","user_id","latitude","longitude","accepted_key"}
        df.to_csv(OUT/(name+".csv"),index=False)
        if name!="fit_certificates":print(name+"\n"+df.to_string(index=False),flush=True)
    (OUT/"receipt.json").write_text(json.dumps(dict(status="COMPLETE",source="same authenticated S2",
      native_only_models=MODELS,within_species=True,spatial_basis_km=[900,2000],native_folds=3,
      fixed_legacy_continuous_climate_caliper=True,observer_split=2,min_users_per_class_fold=MIN_USERS,
      copula_shrinkage=SHRINK,conditional_bootstrap=BOOT,no_new_p_values=True,aggregate_only=True,
      limitations="predictive covariance not biological covariance; local observer holdout not spatially independent; transfer not causal"),indent=2)+"\n")
if __name__=="__main__":
    if "--self-test" in sys.argv:self_test()
    else:main()
