"""Targeted comparison of climate novelty versus sampled native geographic distance.
New biological question requested after the revaluation audit. Fixed data,
distance definitions, local cohort, endpoints; no tuning or causal inference.
"""
from pathlib import Path
import json,sys
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
from analysis.v5 import part2_flowering_domain_transfer as T
C,E,F,R,D,A,N,P,V,W=T.C,T.E,T.F,T.R,T.D,T.A,T.N,T.P,T.V,T.W
OUT=A.ROOT/"part2_frequency_climate_geography"
SEED=20261209
ENDS=C.ENDPOINTS
TERMS=("annual_core95_novel","log_native_geographic_km","log_annual_climate_RMS","log_flowering_climate_RMS")
SPECS={"novelty_only":(0,),"novelty_geography":(0,1),"novelty_geography_flowering":(0,1,3),
       "continuous_distances":(1,2,3)}
CV_MODELS={"destination_only":(),"geography":(1,),"climate":(2,3),"climate_geography":(1,2,3)}
MIN_N=20
MIN_BLOCKS=8

def group_weights(f,g,lab=None,observer=False):
    """Equal group mass; for local comparisons equal class mass as well."""
    w=np.empty(len(f))
    for s in np.unique(g):
        a=g==s
        classes=np.unique(lab[a]) if lab is not None else [None]
        for k in classes:
            ii=np.flatnonzero(a if k is None else a&(lab==k))
            ww=E.weights(f.user_id.to_numpy()[ii]) if observer else np.ones(len(ii))/len(ii)
            w[ii]=ww/len(classes)
    return w/w.sum()

def distances(sn,si,annual,seasonal):
    n=len(sn)
    a,b=F.zscale(annual[:n],annual[n:])
    mu,sd=T.B.scale_exposure(seasonal[:n],C.cellweights(sn))
    c,d=(seasonal[:n]-mu)/sd,(seasonal[n:]-mu)/sd
    xyz=R.unit(sn.latitude,sn.longitude);t=R.unit(si.latitude,si.longitude)
    geo=R.km(cKDTree(xyz).query(t,k=1)[0])
    ca=cKDTree(a).query(b,k=1)[0]/np.sqrt(a.shape[1])
    cf=cKDTree(c).query(d,k=1)[0]/np.sqrt(c.shape[1])
    out=np.column_stack((geo,ca,cf))
    assert np.isfinite(out).all() and (out>=0).all()
    return out

def broad_keep(f,g):
    bl=R.block(f);ok=np.zeros(len(f),bool)
    for s in np.unique(g):
        ix=g==s
        if ix.sum()>=MIN_N and len(np.unique(bl[ix]))>=2:ok|=ix
    return ok

def fit_scope(sp,scope,f,lab,g,x,y,out):
    bl=R.block(f);users=f.user_id.to_numpy()
    for mode in ("equal_group","equal_group_observer"):
        w=group_weights(f,g,lab if scope=="local" else None,mode.endswith("observer"))
        # Fixed within-scope predictor units. Binary class stays 0/1:
        # coefficient is the adjusted probability difference, not a per-SD effect.
        scale=np.sqrt(np.average(R.center(x,g,w)**2,weights=w,axis=0));scale[0]=1.
        out["support"].append(dict(species=sp,scope=scope,weight=mode,records=len(f),
             analogous=int((lab==0).sum()),novel=int((lab==1).sum()),
             blocks=len(np.unique(bl)),groups=len(np.unique(g)),observers=len(np.unique(users)),
             **{t+"_within_sd":float(v) for t,v in zip(TERMS,scale)}))
        for spec,cols in SPECS.items():
            if scope=="broad" and spec=="novelty_only":continue
            ix=list(cols);den=scale[ix];xx=None
            if np.all(den>1e-10):xx=x[:,ix]/den
            for j,ep in enumerate(ENDS):
                ans=None
                if xx is not None and len(np.unique(bl))>=MIN_BLOCKS:
                    try:ans=R.fit(xx,y[:,j],g,bl,users,w,standardize=False)
                    except (ValueError,np.linalg.LinAlgError):pass
                for k,i in enumerate(ix):
                    row=dict(species=sp,scope=scope,weight=mode,spec=spec,endpoint=ep,term=TERMS[i],
                             units="class_0_to_1" if i==0 else "one_within_group_SD",
                             records=len(f),blocks=len(np.unique(bl)),status="not_estimable")
                    if ans is not None:
                        b,se,p,lo,hi,_,cond=ans
                        row.update(estimate=float(b[k]),lo=float(lo[k]),hi=float(hi[k]),condition=float(cond),
                            status="pointwise_interval" if np.isfinite(lo[k]) and np.isfinite(hi[k]) else "descriptive_only")
                    out["coefficients"].append(row)
        # Direct within-stratum group differences in geography and climate:
        # this measures actual balance, not a fitted effect.
        if scope=="local":
            ss=np.unique(g);bb=[];rr=[]
            for s in ss:
                a=(g==s)&(lab==0);b=(g==s)&(lab==1)
                assert a.any() and b.any()
                rr.append(np.average(x[b,1:],axis=0,weights=w[b])-np.average(x[a,1:],axis=0,weights=w[a]))
                bb.append(bl[a][0])
            rr=np.stack(rr)
            for j,term in enumerate(TERMS[1:]):
                out["local_balance"].append(dict(species=sp,weight=mode,term=term,
                     **E.estimate(rr[:,j],np.array(bb),np.ones(len(bb)),SEED)))

def train_project(x,y,g,w,xt,gt,cols):
    """Weighted linear projection with destination intercepts and fixed terms.
    No model or penalty search. Squared error of linear projections is used
    instead of log loss/Brier (event projections need not lie in [0,1])."""
    x=x[:,list(cols)];xt=xt[:,list(cols)]
    if len(cols):
        xc=R.center(x,g,w);yc=R.center(y,g,w)
        sd=np.sqrt(np.average(xc*xc,axis=0,weights=w))
        if np.any(sd<=1e-10):raise ValueError("constant training term")
        mat=xc/sd*np.sqrt(w[:,None])
        if np.linalg.matrix_rank(mat)<len(cols) or np.linalg.cond(mat)>30:raise ValueError("rank/conditioning")
        beta=np.linalg.lstsq(mat,yc*np.sqrt(w[:,None]),rcond=None)[0]/sd[:,None]
    else:beta=np.empty((0,y.shape[1]))
    pred=np.full((len(gt),y.shape[1]),np.nan)
    for s in np.unique(gt):
        a=g==s;b=gt==s
        if not a.any():continue
        pred[b]=np.average(y[a]-x[a]@beta,axis=0,weights=w[a])+xt[b]@beta
    return pred

def validation(sp,f,g,x,y,out,seed):
    fold=W.folds(E.geo(f));bl=R.block(f)
    scores={m:np.full((len(f),4),np.nan) for m in CV_MODELS}
    support=np.zeros(len(f),bool)
    for k in range(3):
        tr=fold!=k;te=fold==k
        assert not set(bl[tr])&set(bl[te])
        allowed=[s for s in np.unique(g[te]) if len(np.unique(bl[tr&(g==s)]))>=2 and (tr&(g==s)).sum()>=MIN_N]
        tr &= np.isin(g,allowed);te &= np.isin(g,allowed)
        status="estimated";temp={}
        if tr.sum()<MIN_N or te.sum()<MIN_N:status="insufficient_support"
        else:
            try:
                w=group_weights(f.loc[tr],g[tr],observer=True)
                for m,cols in CV_MODELS.items():
                    p=train_project(x[tr],y[tr],g[tr],w,x[te],g[te],cols)
                    d=(y[te]-p)**2
                    temp[m]=np.column_stack((d[:,:3].mean(1),d[:,3:12].mean(1),d[:,12:].mean(1),d[:,3+T.LOW]))
                    assert np.isfinite(temp[m]).all()
            except (ValueError,np.linalg.LinAlgError):status="rank_or_support_failed"
        if status=="estimated":
            support[te]=True
            for m,a in temp.items():scores[m][te]=a
        out["validation_coverage"].append(dict(species=sp,fold=k,status=status,training_records=int(tr.sum()),
             target_records=int(te.sum()),training_blocks=len(np.unique(bl[tr])),
             target_blocks=len(np.unique(bl[te])),destinations=len(allowed)))
    if support.sum()<MIN_N:return
    f0=f.loc[support];g0=g[support];b=bl[support]
    w=group_weights(f0,g0,observer=True)
    metrics=("continuous_trait_MSE","marginal_event_squared_error","paired_event_squared_error","low_chroma_squared_error")
    for m in CV_MODELS:
        for j,metric in enumerate(metrics):
            out["validation"].append(dict(species=sp,contrast=m,metric=metric,
                **E.estimate(scores[m][support,j],b,w,seed)))
    for a,bm in (("destination_only","geography"),("destination_only","climate"),
                  ("geography","climate_geography"),("climate","climate_geography"),
                  ("geography","climate")):
        for j,metric in enumerate(metrics):
            delta=scores[a][support,j]-scores[bm][support,j]
            out["validation"].append(dict(species=sp,contrast=a+"_minus_"+bm,metric=metric,
                **E.estimate(delta,b,w,seed)))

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
    lab=F.labels(si,tr,edges,nat,inv,"core95")
    assert tuple(int((lab==k).sum()) for k in (0,1,-1))==P.P.EXPECTED[sp]
    g,local=C.original_local(si,lab)
    assert tuple(int((local&(lab==k)).sum()) for k in (0,1))=={"Cirsium arvense":(6689,6547),"Cirsium vulgare":(9705,7184)}[sp]
    frame=pd.concat([sn,si],ignore_index=True)
    seas,_=T.B.exposure(frame)
    # All previous 161089 observations had complete seasonal exposures.
    assert np.isfinite(seas).all(),"historical seasonal completeness drift"
    dist=distances(sn,si,frame[list(A.AXES)].to_numpy(float),seas)
    y0,y1=F.zscale(sn[R.cols()].to_numpy(float),si[R.cols()].to_numpy(float))
    cut=np.quantile(y0,[.2,.8],axis=0);y=C.profiles(y1,cut)
    x=np.column_stack((lab,np.log1p(dist)))
    region=R.region(si)
    broad=broad_keep(si,region)&(lab>=0)
    for scope,mask,group in (("broad",broad,region),("local",local,g)):
        fit_scope(sp,scope,si.loc[mask].reset_index(drop=True),lab[mask],group[mask],x[mask],y[mask],out)
    validation(sp,si.loc[broad].reset_index(drop=True),region[broad],x[broad],y[broad],out,SEED+1000*index)
    print(sp,"broad",int(broad.sum()),"local",int(local.sum()),flush=True)

def self_test():
    rng=np.random.default_rng(7)
    g=np.repeat(["a","b","c"],40);n=len(g)
    x=rng.normal(size=(n,4));beta=rng.normal(size=(3,5));y=x[:,1:]@beta+np.repeat(np.arange(3),40)[:,None]
    w=np.ones(n)/n
    np.testing.assert_allclose(train_project(x,y,g,w,x,g,(1,2,3)),y,atol=1e-10)
    # Local equal-class weights identify the unadjusted class contrast even
    # with imbalanced sample sizes.
    f=pd.DataFrame(dict(user_id=np.arange(8).astype(str)))
    gg=np.repeat(["a","b"],4);ll=np.array([0,0,0,1,0,1,1,1])
    ww=group_weights(f,gg,ll)
    for a in np.unique(gg):
        for k in (0,1):np.testing.assert_allclose(ww[(gg==a)&(ll==k)].sum(),.25)
    print("PASS fixed projection and balanced local class weight identities",flush=True)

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
    out={k:[] for k in ("support","coefficients","local_balance","validation_coverage","validation")}
    for i,(sp,f) in enumerate(wild.groupby("taxon_name",sort=True)):
        env,_=N._background_species_audit(auth,land.dropna(subset=list(N.VARIABLES)),sp,land)
        species(sp,f.sort_values("obs_id",kind="stable"),env,ref_ids,out,i)
    for k,v in out.items():
        d=pd.DataFrame(v);assert not set(d)&{"obs_id","user_id","latitude","longitude","accepted_key","block"}
        d.to_csv(OUT/(k+".csv"),index=False)
        if k=="coefficients":d=d[d.endpoint=="chroma_low"]
        if k=="validation":d=d[d.metric.isin(("low_chroma_squared_error","marginal_event_squared_error","paired_event_squared_error"))]
        print(k+"\n"+d.to_string(index=False),flush=True)
    (OUT/"receipt.json").write_text(json.dumps(dict(status="COMPLETE",source="authenticated S2 161089",
        predictors=TERMS,specs=SPECS,validation_models=CV_MODELS,
        scope="within destination on broad introduced support; within historical destination/block local strata",
        weights="equal groups/classes as appropriate, observer-balanced sensitivity",
        distance="nearest sampled native record, not route/ancestry; annual and seasonal native-standardized RMS",
        estimator="weighted linear projection; two-way block/observer pointwise intervals when valid; no new p-values",
        validation="three heldout target spatial folds, same test support across models, within known destination, squared errors",
        limits="descriptive observed-photo associations, continuous distances not independent of climate labels, no fitness or causal attribution",
        aggregate_only=True,no_tuning=True),indent=2)+"\n")
if __name__=="__main__":
    if "--self-test" in sys.argv:self_test()
    else:main()
