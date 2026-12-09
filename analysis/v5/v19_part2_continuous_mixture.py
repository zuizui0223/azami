"""Continuous counterpart to original Part II joint probability field.
Both ranges are training candidates; geographic holdout, NOT native-only
transfer. Same authenticated S2, fixed raw five/four-axis climate labels,
K=8 fixed training-only density dictionary, exact observed-data likelihood.
Predicted mixture overlap is a sensitivity, not evidence replacing direct R3.
"""
from pathlib import Path
import json,sys
import numpy as np
import pandas as pd
from scipy.special import logsumexp
from scipy.stats import norm
from analysis.v5 import v19_ecological_bridge as E
from analysis.v5 import v19_part2_mixture_core as M
from analysis.v5 import v19_part2_mixture_events as V
from analysis.v5 import part2_joint_dependence_field as O
P,F,R,D,A,N,W,J=E.P,E.F,E.R,E.D,E.A,E.N,E.W,E.J
OUT=A.ROOT/"v19_part2_continuous_mixture"
SEED=20261209
MODELS=M.MODELS
NAMES=P.NAMES
METRICS=M.METRICS
Q=8192
BOOT=199

def record_weights(f,lab,mode):
    if mode=="records":return np.ones(len(f))
    w=np.empty(len(f))
    g=np.array([f"{a}:{b}" for a,b in zip(R.region(f),R.block(f))])
    for s in np.unique(g):
        for k in (0,1):
            ix=np.flatnonzero((g==s)&(lab==k))
            if not len(ix):raise ValueError("shared strata require both classes")
            if mode=="equal_stratum":ww=np.ones(len(ix))
            else:ww=E.weights(f.user_id.to_numpy()[ix])
            w[ix]=ww/ww.sum()
    return w

def grouped_weights(p,f,w,ids):
    # p has common component dictionary index across folds. Sum the exact
    # row probabilities, never replace geographic data by cell means.
    k=np.searchsorted(ids,R.block(f))
    a=np.column_stack([np.bincount(k,weights=w*p[:,j],minlength=len(ids))
        for j in range(p.shape[1])])
    np.testing.assert_allclose(a.sum(),w.sum(),atol=1e-7,rtol=1e-10)
    return a

def sample(w,mu,c,n,rng):
    w=w/w.sum();k=rng.choice(len(w),size=n,p=w);z=rng.normal(size=(n,3))
    return mu[k]+np.einsum("nij,nj->ni",np.linalg.cholesky(c)[k],z)

def mixture_overlap(pa,pb,fa,fb,wa,wb,mu,c,seed):
    ids=np.union1d(R.block(fa),R.block(fb))
    a=grouped_weights(pa,fa,wa,ids);b=grouped_weights(pb,fb,wb,ids)
    av=a.sum(0)/a.sum();bv=b.sum(0)/b.sum()
    rng=np.random.default_rng(seed)
    q=np.vstack((sample(av,mu,c,Q,rng),sample(bv,mu,c,Q,rng)))
    ld,_=M.logdens(q,mu,c)
    # Stable component density ratios relative to equal proposal mixture.
    pv=(av+bv)/2
    lpr=np.full(len(pv),-np.inf);ix=pv>0;lpr[ix]=np.log(pv[ix])
    lp=logsumexp(ld+lpr,axis=1)
    ratio=np.zeros_like(ld);ratio[:,ix]=np.exp(ld[:,ix]-lp[:,None])
    assert np.isfinite(ratio).all()
    def score(x,y,rows=slice(None)):
        x=x/x.sum();y=y/y.sum()
        d=ratio[rows]@x;e=ratio[rows]@y
        dm=d.mean();em=e.mean()
        # Ratio normalization ensures TV+overlap=1 on numerical support.
        assert dm>0 and em>0
        return float(np.minimum(d/dm,e/em).mean()),float(dm),float(em)
    pt,ma,mb=score(av,bv)
    half1=np.r_[np.arange(Q//2),np.arange(Q,Q+Q//2)]
    half2=np.r_[np.arange(Q//2,Q),np.arange(Q+Q//2,2*Q)]
    h1=score(av,bv,half1)[0];h2=score(av,bv,half2)[0]
    Wb=np.random.default_rng(seed+1).multinomial(len(ids),np.full(len(ids),1/len(ids)),size=BOOT)
    # Batched matrix integration, identical spatial draws for both groups.
    aa=Wb@a;bb=Wb@b
    ok=(aa.sum(1)>0)&(bb.sum(1)>0)
    aa=aa[ok];bb=bb[ok]
    vals=[]
    for k in range(0,len(aa),32):
        x=aa[k:k+32];y=bb[k:k+32]
        d=ratio@(x/x.sum(1,keepdims=True)).T;e=ratio@(y/y.sum(1,keepdims=True)).T
        vals.extend(np.minimum(d/d.mean(0),e/e.mean(0)).mean(0))
    infer=min(len(np.unique(R.block(fa))),len(np.unique(R.block(fb))))>=8 and len(vals)>=.9*BOOT
    lo,hi=np.quantile(vals,[.025,.975]) if infer else (np.nan,np.nan)
    return dict(estimate=pt,lo=lo,hi=hi,bootstrap_valid=len(vals),mc_half_abs_diff=abs(h1-h2),
                reference_integrated_mass=ma,comparison_integrated_mass=mb)

def scores(sp,model,scope,mask,vals,frame,out,seed):
    if mask.sum()<20:return
    for j,metric in enumerate(METRICS):
        out.append(dict(species=sp,model=model,scope=scope,metric=metric,
             **E.estimate(vals[mask,j],R.block(frame)[mask],np.ones(mask.sum()),seed)))

def local_contrasts(sp,definition,model,fr,ll,events,observed,mode,out,seed):
    # Same strata and observer weighting as continuous observational R4.
    g=np.array([f"{a}:{b}" for a,b in zip(R.region(fr),R.block(fr))])
    w=record_weights(fr,ll,mode);ids=np.unique(g);bl=R.block(fr)
    for j,event in enumerate(V.EVENTS):
        for name,v in (("observed",observed[:,j]),("predicted",events[:,j]),
                       ("observed_minus_predicted",observed[:,j]-events[:,j])):
            delta=[];blocks=[]
            for s in ids:
                a,b=(g==s)&(ll==0),(g==s)&(ll==1)
                delta.append(np.average(v[b],weights=w[b])-np.average(v[a],weights=w[a]))
                blocks.append(int(bl[a][0]))
            out.append(dict(species=sp,definition=definition,model=model,weight=mode,
                event=event,metric=name,strata=len(ids),**E.estimate(delta,np.array(blocks),np.ones(len(ids)),seed)))

def species(sp,f,env,ref_ids,out,index):
    cf=f.dropna(subset=list(A.AXES))
    sn0,si0=[cf.loc[cf.range_state==k] for k in A.RANGES]
    en=env[env._range=="native"];ei=env[env._range=="introduced"]
    rn,ri=[cf.loc[(cf.range_state==k)&cf.obs_id.isin(ref_ids)] for k in A.RANGES]
    tr,edges,on,oi=N._pca_env_2d(en,ei,rn,ri,return_grid=True)
    np.testing.assert_allclose(1-abs(on-oi).sum()/2,F.OLD_D[sp],atol=1e-5)
    nat,inv=F.raw_pca(tr,edges,en,ei,sn0,si0)["records"]
    sn,si=[R.eligible(f.loc[f.range_state==k]) for k in A.RANGES]
    assert (len(sn),len(si))==F.COUNTS[sp]
    lab5=F.labels(si,tr,edges,nat,inv,"core95")
    assert tuple(int((lab5==k).sum()) for k in (0,1,-1))==P.P.EXPECTED[sp]
    tr4,e4,n4,i4,_=O.raw_environment(en,ei,sn0,si0,O.FOUR)
    lab4=F.labels(si,tr4,e4,n4,i4,"core95")
    expected4={"Cirsium arvense":8235,"Cirsium vulgare":19744}
    assert int((lab4==1).sum())==expected4[sp]
    ta,tb=F.zscale(sn[R.cols()].to_numpy(float),si[R.cols()].to_numpy(float))
    ca,cb=F.zscale(sn[list(A.AXES)].to_numpy(float),si[list(A.AXES)].to_numpy(float))
    n=len(sn);ni=len(si);y=np.vstack((ta,tb));x=np.vstack((ca,cb))
    frame=pd.concat((sn,si),ignore_index=True);geo=E.geo(frame)
    group=np.r_[np.zeros(n,int),np.ones(ni,int)]
    X0,X5,info=J.hierarchy_design(geo,group,x)
    rad=O.RAD;base=info["base"]
    cols=np.ones(X5.shape[1],bool)
    cols[base+rad]=False;cols[base+5+rad]=False
    cols[base+10+np.arange(info["groups"])*5+rad]=False
    X4=X5[:,cols].tocsr()
    fold=W.folds(geo)
    preds={m:np.zeros((len(frame),3*M.K)) for m in MODELS}
    val={m:np.empty((len(frame),len(METRICS))) for m in MODELS}
    all_mu=[];all_c=[]
    fitrows=[];dictrows=[];baseline_cut=np.quantile(ta,[.2,.8],axis=0)
    for k in range(3):
        test=fold==k;train=~test;nt=train&(group==0)
        assert nt.any() and test.any()
        # Train-only native center/scale. Dictionary trained on BOTH ranges,
        # only on training rows. This is the original S2 descriptive model.
        mu0=y[nt].mean(0);sd0=y[nt].std(0)
        assert np.all(sd0>1e-9)
        z=(y-mu0)/sd0
        w,mu,c,di=M.dictionary(z[train],SEED+100*index+k)
        dictrows.append(dict(species=sp,fold=k,**di))
        off=np.log(w);ld,lm=M.logdens(z,mu,c)
        cut=np.quantile(z[nt],[.2,.8],axis=0)
        ev,_,_=M.comp_stats(mu,c,cut)
        obs=V.event_observed(z[test],cut)
        all_mu.append(mu*sd0+mu0)
        all_c.append(c*sd0[None,:,None]*sd0[None,None,:])
        for m,X in zip(MODELS,(None,X0,X4,X5)):
            if X is None:p=np.broadcast_to(w,(test.sum(),M.K))
            else:
                b,di=M.fit(X[train],ld[train],off)
                fitrows.append(dict(species=sp,fold=k,model=m,**di))
                p=M.predict(X[test],b,off)
                print("gate",sp,k,m,"stationary",di["stationary"],"gradient",di["gradient_l2_per_sqrt_record"],flush=True)
            v,pm,br=M.loss(p,ld[test],lm[test],z[test],obs,mu,c,ev)
            # Log-density and MSE in full native reference units for comparison
            # to archived S2 Gaussian bridge, no fold scale artifact.
            v[:,0]+=np.log(sd0).sum()
            v[:,1]=np.mean((y[test]-(p@mu*sd0+mu0))**2,axis=1)
            val[m][test]=v;preds[m][test,k*M.K:(k+1)*M.K]=p
        print("fold complete",sp,k,"dictionary",dictrows[-1]["converged"],flush=True)
    mu=np.vstack(all_mu);c=np.concatenate(all_c)
    full_ev,_,_=M.comp_stats(mu,c,baseline_cut)
    obs=V.event_observed(y,baseline_cut)
    out["dictionary_diagnostics"].extend(dictrows);out["gate_diagnostics"].extend(fitrows)
    cert=all(z["stationary"] for z in fitrows) and all(z["converged"] for z in dictrows)
    out["coverage"].append(dict(species=sp,section="fit",native_records=n,introduced_records=ni,
        all_stationary=all(z["stationary"] for z in fitrows),all_dictionary_converged=all(z["converged"] for z in dictrows)))
    scopes={"native":group==0,"introduced":group==1}
    for label,ll in (("four",lab4),("five",lab5)):
        for k,name in ((0,"analogous"),(1,"novel")):
            scopes[label+"_"+name]=np.r_[np.zeros(n,bool),ll==k]
    for m in MODELS:
        for scope,mask in scopes.items():
            scores(sp,m,scope,mask,val[m],frame,out["validation"],SEED+index)
    for a,b in (("mixture_constant","mixture_space"),("mixture_space","mixture_four"),("mixture_space","mixture_five")):
        for scope,mask in scopes.items():
            scores(sp,a+"_minus_"+b,scope,mask,val[a]-val[b],frame,out["validation"],SEED+index)
    for dd,(definition,lab) in enumerate((("four_axis_core95",lab4),("five_axis_core95",lab5))):
        use=lab==1
        out["coverage"].append(dict(species=sp,section="R3",definition=definition,native_records=n,
                                    novel_records=int(use.sum())))
        for m,p in preds.items():
            np.testing.assert_allclose(p.sum(1),1,atol=1e-10)
            rr=mixture_overlap(p[:n],p[n:][use],sn,si.loc[use],np.ones(n),np.ones(use.sum()),
                               mu,c,SEED+100*index+dd)
            out["overlap"].append(dict(species=sp,definition=definition,model=m,section="R3_native_novel",
                  weight="records",all_fits_pass=cert,**rr))
        fr,ll,g,keep=P.local_design(si,lab)
        a,b=ll==0,ll==1
        if min(a.sum(),b.sum())<20:continue
        out["coverage"].append(dict(species=sp,section="R4",definition=definition,analogous_records=int(a.sum()),
                        novel_records=int(b.sum()),strata=len(np.unique(g))))
        for mode in ("equal_stratum","equal_stratum_observer"):
            w=record_weights(fr,ll,mode)
            for m,p in preds.items():
                z=p[n:][keep]
                rr=mixture_overlap(z[a],z[b],fr.loc[a],fr.loc[b],w[a],w[b],mu,c,
                                   SEED+1000+100*index+dd)
                out["overlap"].append(dict(species=sp,definition=definition,model=m,section="R4_local",
                      weight=mode,all_fits_pass=cert,**rr))
                local_contrasts(sp,definition,m,fr,ll,z@full_ev,obs[n:][keep],mode,
                                out["local_frequency"],SEED+index)
    print("species complete",sp,"all criteria",cert,flush=True)

def self_test():
    M.self_test()
    rng=np.random.default_rng(2);m=np.array([[-1.,0,0],[1.,0,0]])
    c=np.stack((np.eye(3),np.eye(3)))
    f=pd.DataFrame(dict(latitude=np.linspace(0,3,20),longitude=np.linspace(0,3,20)))
    p=np.tile([.4,.6],(len(f),1))
    z=mixture_overlap(p,p,f,f,np.ones(len(f)),np.ones(len(f)),m,c,2)
    np.testing.assert_allclose(z["estimate"],1,atol=1e-12)
    a=np.tile([1.,0.],(len(f),1));b=np.tile([0.,1.],(len(f),1))
    z=mixture_overlap(a,b,f,f,np.ones(len(f)),np.ones(len(f)),m,c,3)
    np.testing.assert_allclose(z["estimate"],2*norm.cdf(-1),atol=.02)
    print("PASS continuous aggregate overlap identity and analytic Gaussian comparator",flush=True)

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
    out={k:[] for k in ("coverage","validation","overlap","local_frequency","dictionary_diagnostics","gate_diagnostics")}
    for i,(sp,f) in enumerate(wild.groupby("taxon_name",sort=True)):
        env,_=N._background_species_audit(auth,land.dropna(subset=list(N.VARIABLES)),sp,land)
        species(sp,f.sort_values("obs_id",kind="stable"),env,ref_ids,out,i)
    for name,rows in out.items():
        df=pd.DataFrame(rows)
        assert not set(df)&{"obs_id","user_id","latitude","longitude","accepted_key"}
        df.to_csv(OUT/(name+".csv"),index=False)
        if name in ("coverage","overlap"):print(df.to_string(index=False),flush=True)
        if name=="validation":
            print(df[df.metric.isin(("logscore","independent_minus_joint_logscore","all_marginal_brier"))].to_string(index=False),flush=True)
        if name=="local_frequency":
            print(df[df.event.isin(("chroma_low","chroma_middle","chroma_high"))].to_string(index=False),flush=True)
    certified=all(x["stationary"] for x in out["gate_diagnostics"]) and all(x["converged"] for x in out["dictionary_diagnostics"])
    (OUT/"receipt.json").write_text(json.dumps(dict(status="COMPLETE" if certified else "DIAGNOSTIC_ONLY",
         source="authenticated original S2",counts=F.COUNTS,K=M.K,models=MODELS,
         training="both native and introduced, spatial holdout, NOT native-only transfer",
         reference="native z scale and training-only native cuts for validation; full native cuts for descriptive frequency",
         dictionary="same core as original Part I mixture; train-only, both ranges",
         overlap="continuous pooled heldout mixture weights with block evaluation and numerical normalization",
         no_phenotype_categories_for_fit=True,no_global_optimizer_certificate=True,
         no_new_p_values=True,aggregate_only=True),indent=2)+"\n")
if __name__=="__main__":
    if "--self-test" in sys.argv:self_test()
    else:main()
