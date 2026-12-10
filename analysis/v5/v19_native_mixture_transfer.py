"""Fixed native-only transfer of the continuous mixture probability field.
Same S2 source, native spatial folds, native climate support and local R4
strata as the archived Gaussian transfer. Introduced traits never enter fit.
No K, axes, penalty or threshold search. Retrospective sensitivity, not a
prospective independent study; retain failures and prior negative results.
"""
from pathlib import Path
import json,sys
import numpy as np
import pandas as pd
from analysis.v5 import v19_part2_continuous_mixture as Q
from analysis.v5 import v19_ecological_bridge as E
from analysis.v5 import v19_part2_mixture_core as M
from analysis.v5 import v19_part2_mixture_events as V

P,F,R,D,A,N,W=E.P,E.F,E.R,E.D,E.A,E.N,E.W
OUT=A.ROOT/"v19_native_mixture_transfer"
BASE=A.ROOT/"baseline_v19_width"
SEED=20261209
MODELS=("constant","climate","space","space_climate")
EVENTS=V.EVENTS
METRICS=M.METRICS+tuple(e+"_brier" for e in EVENTS)
CONTRASTS=(("constant","climate"),("constant","space"),("space","space_climate"))

def fit_fold(x,y,z,train,test,seed):
    assert not np.any(train&test) and train.any() and test.any()
    # Every fitted quantity is a function of native training traits only.
    mu0=y[train].mean(0);sd0=y[train].std(0)
    assert np.all(sd0>1e-9)
    yy=(y[train]-mu0)/sd0
    w,mu,c,di=M.dictionary(yy,seed)
    ld,_=M.logdens(yy,mu,c);off=np.log(w)
    # The only use of evaluation outcomes is scoring, after all gates fit.
    gates={}
    for m in MODELS:
        if m=="constant":
            gates[m]=(None,None,dict(stationary=True,iterations=0,
                  gradient_l2_per_sqrt_record=0.))
        else:
            xx=E.design(x,z,train,m)
            b,gd=M.fit(xx[train],ld,off)
            gates[m]=(xx[test],b,gd)
    ztest=(y[test]-mu0)/sd0
    lt,lm=M.logdens(ztest,mu,c)
    cut=np.quantile(yy,[.2,.8],axis=0)
    ev,_,_=M.comp_stats(mu,c,cut)
    obs=V.event_observed(ztest,cut)
    scores={};probs={};diagnostics=[]
    for m,(X,b,gd) in gates.items():
        p=np.broadcast_to(w,(test.sum(),M.K)) if b is None else M.predict(X,b,off)
        np.testing.assert_allclose(p.sum(1),1,atol=1e-10)
        val,pm,br=M.loss(p,lt,lm,ztest,obs,mu,c,ev)
        val[:,0]+=np.log(sd0).sum()
        val[:,1]=np.mean((y[test]-(p@mu*sd0+mu0))**2,axis=1)
        scores[m]=np.column_stack((val,br))
        probs[m]=pm
        diagnostics.append(dict(model=m,**gd))
    return scores,probs,obs,diagnostics,di

def emit(sp,scope,mask,values,blocks,rows,seed):
    if mask.sum()<20:return
    bl=blocks[mask];ww=np.ones(mask.sum())
    for m in MODELS:
        for k,metric in enumerate(METRICS):
            rows.append(dict(species=sp,scope=scope,model="mixture_"+m,metric=metric,
                             **E.estimate(values[m][mask,k],bl,ww,seed)))
    for a,b in CONTRASTS:
        for k,metric in enumerate(METRICS):
            if metric=="independent_minus_joint_logscore":continue
            rows.append(dict(species=sp,scope=scope,model="mixture_"+a+"_minus_"+b,metric=metric,
                            **E.estimate((values[a]-values[b])[mask,k],bl,ww,seed)))

def transfer(sp,sn,si,lab,ca,cb,ta,tb,out,seed):
    x=np.vstack((ca,cb));y=np.vstack((ta,tb));n=len(ta)
    z=E.basis(pd.concat((sn,si),ignore_index=True))
    nat=np.arange(len(x))<n
    fold=np.r_[W.folds(E.geo(sn)),np.full(len(si),-1)]
    native={m:np.empty((n,len(METRICS))) for m in MODELS}
    supported=np.zeros(n,bool)
    for k in range(3):
        te=fold==k;tr=nat&~te
        supported[te[:n]]=D.analogue(x[te],x[tr])
        vals,_,_,diag,di=fit_fold(x,y,z,tr,te,seed+k)
        out["dictionary_diagnostics"].append(dict(species=sp,fold=k,**di))
        out["gate_diagnostics"].extend(dict(species=sp,fold=k,**q) for q in diag)
        for m in MODELS:native[m][te[:n]]=vals[m]
        print("native holdout",sp,k,"dictionary",di["converged"],
              "gates",[(q["model"],q["stationary"]) for q in diag],flush=True)
    for scope,mask in (("native_holdout_all",np.ones(n,bool)),
          ("native_holdout_shared_climate",supported),("native_holdout_extrapolation",~supported)):
        emit(sp,scope,mask,native,R.block(sn),out["transfer"],seed)
    # All introduced outcomes stay outside training, including dictionary.
    vals,pr,obs,diag,di=fit_fold(x,y,z,nat,~nat,seed+3)
    out["dictionary_diagnostics"].append(dict(species=sp,fold=-1,**di))
    out["gate_diagnostics"].extend(dict(species=sp,fold=-1,**q) for q in diag)
    shared=D.analogue(cb,ca)
    for scope,mask in (("introduced_all",np.ones(len(tb),bool)),
         ("introduced_analogous",lab==0),("introduced_novel",lab==1),
         ("introduced_shared_climate",shared),("introduced_extrapolation",~shared),
         ("introduced_novel_shared_climate",(lab==1)&shared),
         ("introduced_novel_extrapolation",(lab==1)&~shared)):
        out["coverage"].append(dict(species=sp,scope=scope,records=int(mask.sum()),
                                     blocks=len(np.unique(R.block(si)[mask]))))
        emit(sp,scope,mask,vals,R.block(si),out["transfer"],seed)
    fr,ll,g,keep=P.local_design(si,lab)
    if min((ll==0).sum(),(ll==1).sum())<20:return
    for mode in ("equal_stratum","equal_stratum_observer"):
        for m in MODELS:
            Q.local_contrasts(sp,"five_axis_core95","mixture_"+m,fr,ll,pr[m][keep],
                              obs[keep],mode,out["local"],seed)
        w=Q.record_weights(fr,ll,mode);bl=R.block(fr)
        for k in (0,1):
            ix=ll==k
            vals0=[];bl0=[]
            for s in np.unique(g):
                q=ix&(g==s)
                vals0.append(np.average(shared[keep][q],weights=w[q]))
                bl0.append(int(bl[q][0]))
            out["local_support"].append(dict(species=sp,weight=mode,
                 climate_class="analogous" if k==0 else "novel",strata=len(vals0),
                 **E.estimate(vals0,np.array(bl0),np.ones(len(bl0)),seed)))
    print("native transfer complete",sp,flush=True)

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

def audit(out):
    old=pd.read_csv(BASE/"local.csv")
    old=old[(old.metric=="observed")&(old.event=="chroma_low")][["species","weight","estimate","strata"]].drop_duplicates()
    # Archived width variants have identical observed contrasts; float roundoff
    # may duplicate rows, so explicitly check them rather than selecting one.
    old0=old.groupby(["species","weight"]).agg(estimate=("estimate","mean"),
              spread=("estimate",lambda a:a.max()-a.min()),strata=("strata","first")).reset_index()
    assert old0.spread.max()<1e-12 and len(old0)==4
    f=pd.DataFrame(out["local"])
    f=f[(f.metric=="observed")&(f.event=="chroma_low")]
    c=f.merge(old0,on=["species","weight"],suffixes=("_new","_old"),validate="many_to_one")
    assert len(c)==len(f)==16
    np.testing.assert_array_equal(c.strata_new,c.strata_old)
    np.testing.assert_allclose(c.estimate_new,c.estimate_old,atol=2e-8,rtol=0)
    old=pd.read_csv(BASE/"transfer.csv")
    old=old[old.metric.isin(("logscore","mse","all_marginal_brier","chroma_low_brier"))]
    old=old[old.width_model.isin(("constant_width","climate_width"))].copy()
    # Baseline only: no row-level paired scores archived, no paired inference.
    return c,old

def self_test():
    M.self_test()
    # Training-only dictionary and gates, exact invariance of probabilities
    # to evaluation outcomes. Small synthetic design, no biological claim.
    from scipy import sparse
    rng=np.random.default_rng(72)
    n=900;x=rng.normal(size=(n,5));y=rng.normal(size=(n,3))
    y[:,0]+=x[:,0]*.6
    z=sparse.csr_matrix(rng.normal(size=(n,5))*.2)
    tr=np.arange(n)<600;te=~tr
    s,p,o,_,_=fit_fold(x,y,z,tr,te,SEED)
    yy=y.copy();yy[te]+=2
    ss,pp,oo,_,_=fit_fold(x,yy,z,tr,te,SEED)
    for m in MODELS:
        np.testing.assert_allclose(p[m],pp[m],atol=1e-12,rtol=0)
        assert not np.allclose(s[m],ss[m])
    assert not np.array_equal(o,oo)
    print("PASS introduced/test outcome invariance of trained mixture probabilities",flush=True)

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
    out={k:[] for k in ("transfer","local","coverage","local_support","dictionary_diagnostics","gate_diagnostics")}
    for i,(sp,f) in enumerate(wild.groupby("taxon_name",sort=True)):
        env,_=N._background_species_audit(auth,land.dropna(subset=list(N.VARIABLES)),sp,land)
        species(sp,f.sort_values("obs_id",kind="stable"),env,ref_ids,out,i)
    replay,baseline=audit(out)
    replay.to_csv(OUT/"observed_low_chroma_replay.csv",index=False)
    baseline.to_csv(OUT/"gaussian_baseline_aggregate.csv",index=False)
    print("PASS archived observed local low-chroma contrasts",len(replay),flush=True)
    allpass=all(q["stationary"] for q in out["gate_diagnostics"]) and all(q["converged"] for q in out["dictionary_diagnostics"])
    for name,rows in out.items():
        df=pd.DataFrame(rows)
        assert not set(df)&{"obs_id","user_id","latitude","longitude","accepted_key"}
        df.to_csv(OUT/(name+".csv"),index=False)
        if name=="transfer":
            print(df[df.scope.isin(("native_holdout_all","introduced_novel","introduced_novel_shared_climate","introduced_novel_extrapolation")) & df.metric.isin(("logscore","all_marginal_brier","chroma_low_brier"))].to_string(index=False),flush=True)
        elif name=="local":
            print(df[df.event.isin(("chroma_low","chroma_middle","chroma_high"))].to_string(index=False),flush=True)
        elif name in ("coverage","local_support","dictionary_diagnostics"):print(df.to_string(index=False),flush=True)
    print("all numerical criteria",allpass,flush=True)
    (OUT/"receipt.json").write_text(json.dumps(dict(status="COMPLETE" if allpass else "DIAGNOSTIC_ONLY",
         source="authenticated original S2",counts=F.COUNTS,K=M.K,models=MODELS,
         training="native traits only, native spatial holdout, full native transfer to all introduced",
         scaling="train-only native trait standardization, returned scores in full native SD units",
         novelty="frozen five-axis PCA-env core95, native continuous support separately assessed",
         gate="same fixed continuous mixture core as 48261921181/48263052737",
         prior_width_run=48255017910,observed_replays=len(replay),
         baseline_comparison="aggregate only, not paired",
         no_global_optimality_certificate=True,retrospective_sensitivity=True,
         no_new_p_values=True,aggregate_only=True),indent=2)+"\n")
if __name__=="__main__":
    if "--self-test" in sys.argv:self_test()
    else:main()
