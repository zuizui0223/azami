"""Final targeted V19 R2-R4 bridge: native-only predictive width.
Replay the two archived climate-containing mean models, add only the fixed
V19 scale calibration. Do not alter means or correlation, learn introduced
outcomes, select axes/models, or claim biological variance from residuals.
"""
from pathlib import Path
import json,sys
import numpy as np
import pandas as pd
from scipy.optimize import minimize,check_grad
from scipy.special import ndtr
from scipy.stats import chi2
from analysis.v5 import v19_ecological_bridge as E
F,R,D,A,N,P,W=E.F,E.R,E.D,E.A,E.N,E.P,E.W
OUT=A.ROOT/"v19_native_width_transfer"
BASE=A.ROOT/"baseline_v19_bridge"
MODELS=("climate","space_climate")
RIDGE=.01
LIMIT=2.
GRAD_LIMIT=1e-4
NAMES=E.NAMES
EVENTS=tuple(t+"_"+q for t in NAMES for q in ("low","middle","high"))
SEED=20261209

def design_scale(x,train):
    s=x[train].std(0)
    assert np.all(s>1e-9)
    return np.column_stack((np.ones(len(x)),(x-x[train].mean(0))/s))

def scale_matrix(u,b,base):
    t=np.tanh(u@b/LIMIT)
    return base[None,:]*np.exp(LIMIT*t),1-t*t

def objective(v,u,e,base,rinv):
    b=v.reshape(u.shape[1],3)
    sd,der=scale_matrix(u,b,base)
    z=e/sd;rz=z@rinv
    val=np.mean(np.log(sd).sum(1)+.5*(z*rz).sum(1))+.5*RIDGE*(v@v)
    grad=(u.T@((1-z*rz)*der)/len(e)).ravel()+RIDGE*v
    return val,grad

def fit_scale(u,e):
    c=E.covariance(e);base=np.sqrt(np.diag(c))
    r=c/base[:,None]/base[None,:]
    args=(u,e,base,np.linalg.inv(r))
    v=np.zeros(u.shape[1]*3)
    start=objective(v,*args)[0]
    f=minimize(objective,v,args=args,jac=True,method="L-BFGS-B",
        options={"maxiter":400,"ftol":1e-12,"gtol":1e-7,"maxls":40})
    loss,grad=objective(f.x,*args)
    g=float(np.max(np.abs(grad)))
    if not np.isfinite(loss) or not np.isfinite(g) or g>GRAD_LIMIT or loss>start+1e-9:
        raise RuntimeError("WIDTH_FIT_FAILED "+str(g))
    return c,base,r,f.x.reshape(u.shape[1],3),dict(gradient_max=g,objective=float(loss),initial=float(start),iterations=int(f.nit))

def predict_sd(mu,c,base,r,b,u):
    sd,_=scale_matrix(u,b,base)
    a=np.broadcast_to(c,(len(mu),3,3))
    z=sd[:,:,None]*r[None,:,:]*sd[:,None,:]
    assert np.linalg.eigvalsh(z).min()>0
    return a,z

def score(y,mu,c,cut):
    e=y-mu;l=np.linalg.cholesky(c)
    u=np.linalg.solve(l,e[:,:,None])[:,:,0]
    sd=np.sqrt(np.diagonal(c,axis1=1,axis2=2))
    lo=ndtr((cut[0]-mu)/sd);hi=ndtr((mu-cut[1])/sd)
    p=np.stack((lo,1-lo-hi,hi),axis=-1).reshape(len(y),9)
    ol=(y<cut[0]).astype(float);oh=(y>=cut[1]).astype(float)
    obs=np.stack((ol,1-ol-oh,oh),axis=-1).reshape(len(y),9)
    np.testing.assert_allclose(p.reshape(len(y),3,3).sum(-1),1,atol=1e-12)
    out=dict(logscore=.5*(3*np.log(2*np.pi)+2*np.log(np.diagonal(l,axis1=1,axis2=2)).sum(1)+(u*u).sum(1)),
             mse=(e*e).mean(1),joint90=((u*u).sum(1)<=chi2.ppf(.90,3)).astype(float),
             all_marginal_brier=((p-obs)**2).mean(1))
    for j,k in enumerate(EVENTS):
        out[k+"_probability"]=p[:,j]
        out[k+"_observed"]=obs[:,j]
        out[k+"_brier"]=(p[:,j]-obs[:,j])**2
    return out

def calibration(x,y,z,fold,nat,train,holdout,m,cert):
    # Inner training labels only; all predictions used to calibrate covariance
    # are from an entirely held-out native geographic fold.
    ee=[];uu=[]
    u=design_scale(x,train)
    for h in holdout:
        va=fold==h;tr=train&~va
        assert tr.any() and np.all(train[va])
        xx=E.design(x,z,tr,m);b,gap=E.fit(xx[tr],y[tr])
        ee.append(y[va]-xx[va]@b);uu.append(u[va])
        cert.append(dict(role="inner",inner=int(h),gap=gap))
    c,base,r,b,di=fit_scale(np.vstack(uu),np.vstack(ee))
    cert.append(dict(role="scale",inner=-1,**di))
    xx=E.design(x,z,train,m);beta,gap=E.fit(xx[train],y[train])
    cert.append(dict(role="outer",inner=-1,gap=gap))
    return xx@beta,c,base,r,b,u

def summarize(sp,scope,base_model,vals,mask,blocks,out,seed):
    if mask.sum()<20:return
    w=np.ones(mask.sum());bl=blocks[mask]
    for j,name in enumerate(("constant_width","climate_width")):
        for metric,v in vals[j].items():
            out.append(dict(species=sp,scope=scope,mean_model=base_model,width_model=name,metric=metric,
                 **E.estimate(v[mask],bl,w,seed)))
    for metric in ("logscore","all_marginal_brier",*(k+"_brier" for k in EVENTS)):
        out.append(dict(species=sp,scope=scope,mean_model=base_model,width_model="constant_minus_climate_width",metric=metric,
                  **E.estimate((vals[0][metric]-vals[1][metric])[mask],bl,w,seed)))

def local_rows(sp,si,lab,shared,vals,mean_model,out,seed):
    f,ll,g,keep=P.local_design(si,lab);ids=np.unique(g)
    if min((ll==0).sum(),(ll==1).sum())<20:return
    users=f.user_id.to_numpy();blocks=R.block(f)
    # Same historic matched support. Extrapolated records are NOT dropped
    # silently; report class fractions under exact same weights.
    for mode in ("equal_stratum","equal_stratum_observer"):
        design=[]
        for s in ids:
            groups=[]
            for k in (0,1):
                ix=np.flatnonzero((g==s)&(ll==k));w=np.ones(len(ix))
                if mode.endswith("observer"):
                    _,j,c=np.unique(users[ix],return_inverse=True,return_counts=True)
                    w=1/c[j]
                groups.append((ix,w/w.sum()))
            design.append((int(blocks[groups[0][0][0]]),groups))
        bl=np.array([b for b,_ in design])
        for event in EVENTS:
            for k,name in enumerate(("constant_width","climate_width")):
                obs=vals[k][event+"_observed"][keep];pred=vals[k][event+"_probability"][keep]
                for label,v in (("observed",obs),("predicted",pred),("observed_minus_predicted",obs-pred)):
                    delta=np.array([w1@v[ix1]-w0@v[ix0] for _,((ix0,w0),(ix1,w1)) in design])
                    out.append(dict(species=sp,mean_model=mean_model,width_model=name,weight=mode,
                        event=event,metric=label,strata=len(bl),**E.estimate(delta,bl,np.ones(len(bl)),seed)))
            dp=(vals[1][event+"_probability"]-vals[0][event+"_probability"])[keep]
            delta=np.array([w1@dp[ix1]-w0@dp[ix0] for _,((ix0,w0),(ix1,w1)) in design])
            out.append(dict(species=sp,mean_model=mean_model,width_model="climate_minus_constant_width",weight=mode,
                 event=event,metric="predicted",strata=len(bl),**E.estimate(delta,bl,np.ones(len(bl)),seed)))
        for k in (0,1):
            v=np.array([w@shared[keep][ix] for _,groups in design for ix,w in [groups[k]]])
            out.append(dict(species=sp,mean_model=mean_model,width_model="support",weight=mode,
                event="analogous" if k==0 else "novel",metric="native_climate_support_fraction",strata=len(bl),
                **E.estimate(v,bl,np.ones(len(bl)),seed)))

def transfer(sp,sn,si,lab,ca,cb,ta,tb,out,seed):
    x=np.vstack((ca,cb));y=np.vstack((ta,tb));n=len(ta)
    z=E.basis(pd.concat([sn,si],ignore_index=True));nat=np.arange(len(x))<n
    fold=np.r_[W.folds(E.geo(sn)),np.full(len(si),-1)]
    support=np.zeros(n,bool)
    for k in range(3):
        te=fold==k;tr=nat&~te
        support[te[:n]]=D.analogue(x[te],x[tr])
    shared=D.analogue(cb,ca)
    for m in MODELS:
        native=[{},{}]
        for k in range(3):
            te=fold==k;tr=nat&~te
            crows=[]
            mu,c,base,r,b,u=calibration(x,y,z,fold,nat,tr,[h for h in range(3) if h!=k],m,crows)
            out["fit_certificates"].extend(dict(species=sp,mean_model=m,outer=k,**q) for q in crows)
            cut=np.quantile(y[tr],[.2,.8],axis=0)
            for j,cc in enumerate(predict_sd(mu[te],c,base,r,b,u[te])):
                sc=score(y[te],mu[te],cc,cut)
                for a,v in sc.items():
                    if a not in native[j]:native[j][a]=np.empty(n)
                    native[j][a][te[:n]]=v
        for scope,mask in (("native_holdout_all",np.ones(n,bool)),("native_holdout_shared_climate",support),
                           ("native_holdout_extrapolation",~support)):
            summarize(sp,scope,m,native,mask,R.block(sn),out["transfer"],seed)
        crows=[]
        mu,c,base,r,b,u=calibration(x,y,z,fold,nat,nat,list(range(3)),m,crows)
        out["fit_certificates"].extend(dict(species=sp,mean_model=m,outer=-1,**q) for q in crows)
        cut=np.quantile(ta,[.2,.8],axis=0)
        iv=[score(tb,mu[~nat],cc,cut) for cc in predict_sd(mu[~nat],c,base,r,b,u[~nat])]
        for scope,mask in (("introduced_all",np.ones(len(tb),bool)),("introduced_analogous",lab==0),
                           ("introduced_novel",lab==1),("introduced_shared_climate",shared),
                           ("introduced_extrapolation",~shared),
                           ("introduced_novel_shared_climate",(lab==1)&shared),
                           ("introduced_novel_extrapolation",(lab==1)&~shared)):
            summarize(sp,scope,m,iv,mask,R.block(si),out["transfer"],seed)
        local_rows(sp,si,lab,shared,iv,m,out["local"],seed)
        print("width transfer complete",sp,m,flush=True)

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

def replay(out):
    old=pd.read_csv(BASE/"transfer.csv")
    keep=old.model.isin(MODELS)&old.metric.isin(("logscore","mse","low_chroma_brier"))
    old=old.loc[keep,["species","scope","model","metric","estimate"]].rename(columns={"model":"mean_model"})
    old["metric"]=old.metric.replace({"low_chroma_brier":"chroma_low_brier"})
    f=pd.DataFrame(out["transfer"])
    f=f[(f.width_model=="constant_width")&f.metric.isin(("logscore","mse","chroma_low_brier"))]
    c=f.merge(old,on=["species","scope","mean_model","metric"],suffixes=("_new","_old"),validate="one_to_one")
    assert len(c)==len(old)==len(f)
    c["difference"]=c.estimate_new-c.estimate_old
    if c.difference.abs().max()>2e-5:raise RuntimeError("PRIOR_TRANSFER_SCORE_REPLAY_FAILED")
    old=pd.read_csv(BASE/"low_chroma_transfer.csv")
    old=old[old.model.isin(MODELS)].rename(columns={"model":"mean_model"})
    f=pd.DataFrame(out["local"])
    f=f[(f.width_model=="constant_width")&(f.event=="chroma_low")]
    d=f.merge(old[["species","mean_model","weight","metric","estimate"]],on=["species","mean_model","weight","metric"],
              suffixes=("_new","_old"),validate="one_to_one")
    assert len(d)==len(old)==len(f)==24
    d["difference"]=d.estimate_new-d.estimate_old
    if d.difference.abs().max()>2e-5:raise RuntimeError("PRIOR_LOCAL_PROBABILITY_REPLAY_FAILED")
    print("PASS replay",len(c),len(d),"max diff",max(c.difference.abs().max(),d.difference.abs().max()),flush=True)
    return c,d

def self_test():
    rng=np.random.default_rng(92);n=12000
    u=np.column_stack((np.ones(n),rng.uniform(-1,1,n)))
    sd=np.exp(u[:,1,None]*np.array([.65,-.4,.1]))
    y=rng.normal(size=(n,3))*sd
    c,base,r,b,di=fit_scale(u[:6000],y[:6000])
    v=rng.normal(scale=.1,size=6);args=(u[:200],y[:200],base,np.linalg.inv(r))
    assert check_grad(lambda z:objective(z,*args)[0],lambda z:objective(z,*args)[1],v)<2e-5
    a,z=predict_sd(y[6000:],c,base,r,b,u[6000:])
    cut=np.quantile(y[:6000],[.2,.8],axis=0)
    s0=score(y[6000:],np.zeros_like(y[6000:]),a,cut)
    s1=score(y[6000:],np.zeros_like(y[6000:]),z,cut)
    assert s0["logscore"].mean()>s1["logscore"].mean()
    np.testing.assert_allclose(s0["mse"],s1["mse"])
    rr=E.score(y[6000:],np.zeros_like(y[6000:]),c,cut[0,NAMES.index("chroma")])
    np.testing.assert_allclose(s0["logscore"],rr["logscore"])
    np.testing.assert_allclose(s0["chroma_low_brier"],rr["low_chroma_brier"])
    print("PASS scale gradient, heldout synthetic width, fixed mean and legacy score identities",flush=True)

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
    out={k:[] for k in ("transfer","local","fit_certificates")}
    for i,(sp,f) in enumerate(wild.groupby("taxon_name",sort=True)):
        env,_=N._background_species_audit(auth,land.dropna(subset=list(N.VARIABLES)),sp,land)
        species(sp,f.sort_values("obs_id",kind="stable"),env,ref_ids,out,i)
    c,d=replay(out)
    c.to_csv(OUT/"score_replay.csv",index=False);d.to_csv(OUT/"local_replay.csv",index=False)
    for name,rows in out.items():
        df=pd.DataFrame(rows)
        assert not set(df)&{"obs_id","user_id","latitude","longitude","accepted_key"}
        df.to_csv(OUT/(name+".csv"),index=False)
        if name=="transfer":
            print(df[(df.width_model=="constant_minus_climate_width") & df.scope.isin(["native_holdout_all","introduced_novel","introduced_novel_shared_climate","introduced_novel_extrapolation"]) & df.metric.isin(["logscore","all_marginal_brier","chroma_low_brier"])].to_string(index=False),flush=True)
        if name=="local":
            print(df[df.event.isin(["chroma_low","chroma_middle","chroma_high"])].to_string(index=False),flush=True)
    (OUT/"receipt.json").write_text(json.dumps(dict(status="COMPLETE",baseline_run=48251332048,
      score_replay=len(c),local_replay=len(d),max_score_replay_error=float(c.difference.abs().max()),
      max_local_replay_error=float(d.difference.abs().max()),models=MODELS,scale_ridge=RIDGE,scale_limit=LIMIT,
      source="same authenticated S2",cutpoints="native species-specific train-only q20/q80, full native for transfer",
      calibration="native cross-predicted residuals, fixed correlation; not biological variance",
      uncertainty="conditional native or introduced geographic block evaluation, not refit",
      final_targeted_transfer=True,no_new_p_values=True,aggregate_only=True),indent=2)+"\n")
if __name__=="__main__":
    if "--self-test" in sys.argv:self_test()
    else:main()
