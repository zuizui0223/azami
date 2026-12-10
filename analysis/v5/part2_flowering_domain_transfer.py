"""Part II: independent flowering-exposure domain and native repertoire transport.

Use the historical annual novelty definition for all primary target groups.
An annual and a flowering-exposure reference are separate alternatives,
not a relaxed intersection. Same native complete roster and target
observations; empirical continuous trait density and explicit abstention
outside donor support. No introduced phenotype in fitted references.
"""
from pathlib import Path
import json,sys
import numpy as np
import pandas as pd
from scipy.spatial.distance import cdist
from scipy.special import logsumexp
from analysis.v5 import part2_redistribution_mechanism_audit as B
C,E,F,R,D,A,N,P,V=B.C,B.E,B.F,B.R,B.D,B.A,B.N,B.P,B.V
W=C.W
OUT=A.ROOT/"part2_flowering_domain_transfer"
SEED=20261209
H=F.H
MODELS=("constant_native","annual","flowering")
ENDS=C.ENDPOINTS
SCORES=("logscore","mse","all_marginal_brier","all_pair_brier","low_chroma_brier")
LOW=V.EVENTS.index("chroma_low")
# Complete reference is required for all alternatives. Annual labels remain
# frozen, and the seasonal caliper is not a new choice made on outcomes.

def weighted_density(query,source,w):
    w=np.asarray(w,float);w=w/w.sum();const=(H*np.sqrt(2*np.pi))**(-source.shape[1])
    out=np.empty(len(query));step=max(16,min(256,2000000//len(source)))
    for j in range(0,len(query),step):
        d=cdist(query[j:j+step],source,"sqeuclidean");d*=(-.5/H**2)
        np.exp(d,out=d);out[j:j+step]=const*(d@w)
    return out

def logscore(y,z,w):
    """Proper continuous log density for the fixed Gaussian KDE. Stable tails."""
    w=w/w.sum();out=np.empty(len(z));step=max(16,min(256,2000000//len(y)))
    c=y.shape[1]*np.log(H*np.sqrt(2*np.pi));lw=np.log(w)
    for j in range(0,len(z),step):
        d=cdist(z[j:j+step],y,"sqeuclidean");d*=(-.5/H**2);d+=lw[None,:]
        out[j:j+step]=c-logsumexp(d,axis=1)
    return out

def empirical_predict(src,x,t,y,z,cut,w,annual_src,season_src):
    """Exact historical RMS / max-axis rule; dimensionality of the query
    determines RMS scaling, not its outcome. No soft extrapolation."""
    n=len(t);p=C.profiles(y,cut);cells=C.cellids(src)
    result=dict(ok=np.zeros(n,bool),pred=np.full((n,len(ENDS)),np.nan),
        nll=np.full(n,np.nan),expected_annual=np.full((n,5),np.nan),
        expected_seasonal=np.full((n,3),np.nan),donor_records=np.zeros(n,int),
        donor_cells=np.zeros(n,int),donor_ess=np.full(n,np.nan))
    _,iv=np.unique(t,axis=0,return_inverse=True);order,by=C.grouped_target_indices(iv)
    for k,_,ix,ww in C.neighbours(x,t,w,cells):
        start,count=by[k];jj=order[start:start+count]
        result["ok"][jj]=True;result["pred"][jj]=ww@p[ix]
        result["nll"][jj]=logscore(y[ix],z[jj],ww)
        result["expected_annual"][jj]=ww@annual_src[ix]
        result["expected_seasonal"][jj]=ww@season_src[ix]
        result["donor_records"][jj]=len(ix)
        result["donor_cells"][jj]=len(np.unique(cells[ix]))
        result["donor_ess"][jj]=1/(ww@ww)
    if result["ok"].any():
        np.testing.assert_allclose(result["pred"][result["ok"],3:12].reshape(-1,3,3).sum(2),1,atol=1e-10)
    return result

def predict(src,tar,x,s,y,z,cut,w,ax,ss):
    # Trait scales already learned on the native training roster. Return
    # empirical probability predictions and KDE NLL on matching support.
    n=len(tar);prof=C.profiles(y,cut);v=w@prof
    constant=dict(ok=np.ones(n,bool),pred=np.broadcast_to(v,(n,len(v))).copy(),
          nll=logscore(y,z,w),expected_annual=np.broadcast_to(w@x,(n,5)).copy(),
          expected_seasonal=np.broadcast_to(w@s,(n,3)).copy(),
          donor_records=np.full(n,len(src)),donor_cells=np.full(n,len(np.unique(C.cellids(src)))),
          donor_ess=np.full(n,1/(w@w)))
    models=dict(constant_native=constant,
          annual=empirical_predict(src,x,ax,y,z,cut,w,x,s),
          flowering=empirical_predict(src,s,ss,y,z,cut,w,x,s))
    return models

def scores(m,obs,z,jac):
    pp=m["pred"];p=pp[:,3:];b=(p-obs[:,3:])**2
    return np.column_stack((m["nll"]+jac,np.mean((z-pp[:,:3])**2,axis=1),
            np.mean(b[:,:9],axis=1),np.mean(b[:,9:],axis=1),b[:,LOW]))

def model_fold(src,tar,xa,xb,sa,sb,ya,yb,ref_sd):
    # Annual scaling matches historic original unweighted native SD,
    # seasonal scaling reuses prior native cell-weighted convention.
    x0,x1=F.zscale(xa,xb)
    w=C.cellweights(src)
    mu,sd=B.scale_exposure(sa,w);s0,s1=(sa-mu)/sd,(sb-mu)/sd
    z0,z1=F.zscale(ya,yb);cut=np.quantile(z0,[.2,.8],axis=0)
    m=predict(src,tar,x0,s0,z0,z1,cut,w,x1,s1)
    obs=C.profiles(z1,cut)
    jac=float(np.log(ya.std(0)/ref_sd).sum())
    vals={k:scores(v,obs,z1,jac) for k,v in m.items()}
    return m,vals,obs,(x0,x1,s0,s1,z0,z1,cut,w)

def score_rows(sp,scope,f,mask,vals,models,out,seed):
    bl=R.block(f);n=int(mask.sum())
    common=mask&models["annual"]["ok"]&models["flowering"]["ok"]
    out["transfer_coverage"].append(dict(species=sp,scope=scope,records=n,
        annual_supported=int((mask&models["annual"]["ok"]).sum()),
        flowering_supported=int((mask&models["flowering"]["ok"]).sum()),
        both_supported=int(common.sum()),blocks=len(np.unique(bl[common]))))
    choices=[("all_constant",mask,("constant_native",)),
             ("annual_own_support",mask&models["annual"]["ok"],("constant_native","annual")),
             ("flowering_own_support",mask&models["flowering"]["ok"],("constant_native","flowering")),
             ("common_support",common,MODELS)]
    for support,use,names in choices:
        if use.sum()<C.MIN_TARGET:continue
        b=bl[use];w=np.ones(use.sum())
        for name in names:
            for j,metric in enumerate(SCORES):
                v=vals[name][use,j];assert np.isfinite(v).all()
                out["scores"].append(dict(species=sp,scope=scope,support=support,model=name,
                    metric=metric,**E.estimate(v,b,w,seed)))
        for left,right in (("constant_native","annual"),("constant_native","flowering"),("annual","flowering")):
            if left not in names or right not in names:continue
            # Same evaluation target and same continuous outcome units. No
            # comparison of own-support scores between different models.
            for j,metric in enumerate(SCORES):
                d=vals[left][use,j]-vals[right][use,j]
                out["scores"].append(dict(species=sp,scope=scope,support=support,model=left+"_minus_"+right,
                    metric=metric,**E.estimate(d,b,w,seed)))

def native_cv(sp,sn,x,s,y,fold,out,seed):
    # Original outer native geographic folds are assigned before exposure
    # screening. Refit scales, cutpoints, donor weights and reference on the
    # two training folds only. No reuse of full-native outcomes in fit.
    n=len(sn);models={k:dict(ok=np.zeros(n,bool)) for k in MODELS}
    vals={k:np.full((n,len(SCORES)),np.nan) for k in MODELS}
    for k in range(3):
        te=fold==k;tr=~te
        src=sn.loc[tr].reset_index(drop=True);tar=sn.loc[te].reset_index(drop=True)
        assert not set(R.block(src))&set(R.block(tar))
        m,v,_,_=model_fold(src,tar,x[tr],x[te],s[tr],s[te],y[tr],y[te],y.std(0))
        for name in MODELS:
            vals[name][te]=v[name];models[name]["ok"][te]=m[name]["ok"]
        score_rows(sp,"native_fold_"+str(k),tar,np.ones(len(tar),bool),v,m,out,seed+k)
        print(sp,"native fold",k,"annual/flowering support",m["annual"]["ok"].sum(),m["flowering"]["ok"].sum(),flush=True)
    score_rows(sp,"native_holdout",sn,np.ones(n,bool),vals,models,out,seed)

def hdr_membership(a,b,seed):
    # Fixed native-only MC reference. It is an observed-exposure HDR, not
    # background-corrected niche, physiological tolerance or AOA.
    w=np.ones(len(a));rng=np.random.default_rng(seed)
    q=P.proposal(a,w,P.M,rng);d=weighted_density(q,a,w)
    cutoff=float(np.quantile(d,.05))
    bd=weighted_density(b,a,w)
    return bd>=cutoff,cutoff,float(abs(np.quantile(d[:P.M//2],.05)-np.quantile(d[P.M//2:],.05))/max(cutoff,1e-300))

def geometry(sp,sn,si,lab,x0,x1,s0,s1,y,z,out,seed):
    # Exactly three axes on identical record support. Annual climate PCA3
    # standardized to native PC SD, exposure3 to native record SD for this
    # geometry comparison only. Match h=.5 and same block bootstrap draws.
    from analysis.v5.v143_part2_raw_regional_same_cohort import pca3
    a,b,expl=pca3(x0,x1)
    u,v=F.zscale(s0,s1)
    aa,ca,da=hdr_membership(a,b,seed+1)
    ss,cs,ds=hdr_membership(u,v,seed+2)
    out["geometry_reference"].append(dict(species=sp,annual_PC3_explained=expl,
         annual_HDR_cut=ca,flowering_HDR_cut=cs,annual_cut_half_relative_diff=da,flowering_cut_half_relative_diff=ds))
    for scope,mask in (("all_introduced",np.ones(len(si),bool)),
                       ("north",si.latitude.to_numpy()>=0),("south",si.latitude.to_numpy()<0)):
        for k in (0,1):
            m=mask&(lab==k)
            if not m.any():continue
            out["novelty_transition"].append(dict(species=sp,scope=scope,annual_core_class=k,records=int(m.sum()),
                 annual3_HDR_inside=int((m&aa).sum()),flowering3_HDR_inside=int((m&ss).sum()),
                 both_HDR_inside=int((m&aa&ss).sum()),annual_outside_flowering_inside=int((m&~aa&ss).sum()),
                 annual_inside_flowering_outside=int((m&aa&~ss).sum()),
                 both_HDR_outside=int((m&~aa&~ss).sum()),blocks=len(np.unique(R.block(si)[m]))))
    novel=lab==1
    if novel.sum()<C.MIN_TARGET:return ss
    o={"probability":[],"mc_halves":[]};draws={};pt={}
    for name,src,tgt in (("annual_climate3",a,b),("flowering_exposure3",u,v),("trait3",y,z)):
        _,point,dd=P.r3_density(sp,name,src,tgt[novel],sn,si.loc[novel],seed,o)
        pt[name]=point;draws[name]=dd
    out["geometry"].extend(o["probability"]);out["geometry_mc"].extend(o["mc_halves"])
    for left,right in (("flowering_exposure3","annual_climate3"),("trait3","flowering_exposure3")):
        key="overlap_difference"
        q={key:pt[left]["overlap"]-pt[right]["overlap"]}
        dd=[{key:l.get("overlap",np.nan)-r.get("overlap",np.nan)} for l,r in zip(draws[left],draws[right])]
        P.mass_rows(out["geometry_contrast"],dict(species=sp,contrast=left+"_minus_"+right),q,dd,
           min(len(np.unique(R.block(sn))),len(np.unique(R.block(si.loc[novel]))))>=8,.975)
    return ss

def local(sp,sn,si,lab,base,models,obs,scales,out,seed):
    x0,x1,s0,s1,y,z,cut,w=scales
    g=np.array([f"{a}:{b}" for a,b in zip(R.region(si),R.block(si))])
    for scope,eligible,keys in (
        ("annual_own_support",models["annual"]["ok"],("constant_native","annual")),
        ("flowering_own_support",models["flowering"]["ok"],("constant_native","flowering")),
        ("common_support",models["annual"]["ok"]&models["flowering"]["ok"],MODELS)):
        keep=B.local_support(si,lab,g,base,eligible)
        B.summarize(sp,scope,si,lab,g,keep,obs,{k:models[k] for k in keys},x1,s1,out,seed)
        if scope!="common_support":continue
        # Signed contrast-of-contrasts in all three traits. On exactly the
        # same local targets, each transported KDE uses native donors only.
        n=[int((keep&(lab==k)).sum()) for k in (0,1)]
        if min(n)<C.MIN_TARGET or len(np.unique(R.block(si)[keep]))<C.MIN_BLOCKS:continue
        for model,a,b in (("annual",x0,x1),("flowering",s0,s1)):
            for mode in ("equal_stratum","equal_stratum_observer"):
                C.density_contrast(dict(species=sp,comparison="actual_introduced",source=model,scope=scope),
                    sn,si,a,b,y,z,cut,w,lab,g,keep,mode,out,seed)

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
    fold=W.folds(E.geo(sn));g,base=C.original_local(si,lab)
    assert tuple(int((base&(lab==k)).sum()) for k in (0,1))=={"Cirsium arvense":(6689,6547),"Cirsium vulgare":(9705,7184)}[sp]
    frame=pd.concat([sn,si],ignore_index=True);n=len(sn);seas,dates=B.exposure(frame)
    good=np.isfinite(seas).all(1);gn,gi=good[:n],good[n:]
    out["complete_coverage"].append(dict(species=sp,native=len(sn),introduced=len(si),
        native_complete=int(gn.sum()),introduced_complete=int(gi.sum()),
        annual_novel_total=int((lab==1).sum()),annual_novel_complete=int(((lab==1)&gi).sum())))
    # Fix annual labels and original local cohort before complete-case
    # restriction. Recheck proximity on retained targets later.
    sn=sn.loc[gn].reset_index(drop=True);si=si.loc[gi].reset_index(drop=True)
    fold=fold[gn];lab=lab[gi];base=base[gi]
    x,t=sn[list(A.AXES)].to_numpy(float),si[list(A.AXES)].to_numpy(float)
    y,z=sn[R.cols()].to_numpy(float),si[R.cols()].to_numpy(float)
    s,u=seas[:n][gn],seas[n:][gi]
    seed=SEED+1000*index
    native_cv(sp,sn,x,s,y,fold,out,seed)
    models,vals,obs,scales=model_fold(sn,si,x,t,s,u,y,z,y.std(0))
    for scope,mask in (("introduced_all",np.ones(len(si),bool)),("introduced_analogous",lab==0),
                       ("introduced_annual_novel",lab==1),("introduced_novel_north",(lab==1)&(si.latitude.to_numpy()>=0)),
                       ("introduced_novel_south",(lab==1)&(si.latitude.to_numpy()<0))):
        score_rows(sp,scope,si,mask,vals,models,out,seed)
    x0,x1,s0,s1,y0,z0,cut,w=scales
    familiar=geometry(sp,sn,si,lab,x0,x1,s,u,y0,z0,out,seed)
    for scope,mask in (("introduced_annual_novel_flowering_HDR_inside",(lab==1)&familiar),
                       ("introduced_annual_novel_flowering_HDR_outside",(lab==1)&~familiar)):
        score_rows(sp,scope,si,mask,vals,models,out,seed)
    local(sp,sn,si,lab,base,models,obs,scales,out,seed)
    print(sp,"complete",len(sn),len(si),"flowering support novel",int((models["flowering"]["ok"]&(lab==1)).sum()),flush=True)

def self_test():
    rng=np.random.default_rng(26)
    n=36;src=pd.DataFrame(dict(latitude=np.repeat([0.,1.,2.,3.],9),
         longitude=np.repeat([0.,1.,2.,3.],9),user_id=[str(i) for i in range(n)]))
    tar=src.iloc[:3].copy()
    y=rng.normal(size=(n,3));z=rng.normal(size=(3,3))
    x=rng.normal(scale=.01,size=(n,5));s=rng.normal(scale=.01,size=(n,3))
    xt=np.vstack((np.zeros((2,5)),np.ones((1,5))*10))
    st=np.vstack((np.zeros((1,3)),np.ones((1,3))*10,np.zeros((1,3))))
    cut=np.quantile(y,[.2,.8],axis=0);w=C.cellweights(src)
    m=predict(src,tar,x,s,y,z,cut,w,xt,st)
    np.testing.assert_array_equal(m["annual"]["ok"],[True,True,False])
    np.testing.assert_array_equal(m["flowering"]["ok"],[True,False,True])
    np.testing.assert_allclose(m["annual"]["pred"][0],m["flowering"]["pred"][0])
    np.testing.assert_allclose(m["annual"]["nll"][0],m["flowering"]["nll"][0])
    np.testing.assert_allclose(np.exp(-logscore(y,z,w)),weighted_density(z,y,w),rtol=1e-10)
    m2=predict(src,tar,x,s,y,z+5,cut,w,xt,st)
    for k in MODELS:
        np.testing.assert_allclose(m[k]["pred"],m2[k]["pred"],equal_nan=True)
        np.testing.assert_array_equal(m[k]["ok"],m2[k]["ok"])
    print("PASS separate environmental support, continuous KDE score and outcome-invariance tests",flush=True)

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
    out={k:[] for k in ("complete_coverage","transfer_coverage","scores","geometry_reference","geometry","geometry_mc",
          "geometry_contrast","novelty_transition","coverage","contrasts","balance","donor_profile","density","mc_halves")}
    for i,(sp,f) in enumerate(wild.groupby("taxon_name",sort=True)):
        env,_=N._background_species_audit(auth,land.dropna(subset=list(N.VARIABLES)),sp,land)
        species(sp,f.sort_values("obs_id",kind="stable"),env,ref_ids,out,i)
    for name,rows in out.items():
        d=pd.DataFrame(rows);assert not set(d)&{"obs_id","user_id","latitude","longitude","accepted_key"}
        d.to_csv(OUT/(name+".csv"),index=False)
        if name in ("complete_coverage","transfer_coverage","geometry_contrast","novelty_transition","coverage","density"):
            print(name+"\n"+d.to_string(index=False),flush=True)
        if name=="scores" and len(d):
            print(d[(d.metric=="logscore") & d.scope.isin(("native_holdout","introduced_annual_novel","introduced_all"))].to_string(index=False),flush=True)
        if name=="contrasts" and len(d):
            print(d[(d.endpoint=="chroma_low")&d.metric.str.contains("delta")].to_string(index=False),flush=True)
    receipt=dict(status="COMPLETE",annual_definition="fixed historical five-axis core95",
        source="authenticated S2, date/exposure complete case on same native/introduced source",
        flowering="verified WorldClim 2.1 observation-month prec/srad and previous-month tmax",
        geometry="3D annual PCA, exposure, trait, native record SD, h=.5; observed exposure not available-climate niche",
        donor_models=MODELS,reference="training-only native outcomes, equal native occupied cell weights",
        native_folds="original spatial folds before exposure screening",caliper=A.CALIPER,max_axis=A.MAX_AXIS,
        min_donors=C.MIN_DONORS,min_cells=C.MIN_CELLS,min_target=C.MIN_TARGET,min_blocks=C.MIN_BLOCKS,
        logscore="continuous KDE in common native trait units; empirical event Brier, no hard response bins",
        local="original annual R4, recheck local support; own and shared cohorts distinguished",
        uncertainty="conditional on donor reference and support; no refit, no new p-values",
        no_causal_claim=True,aggregate_only=True)
    (OUT/"receipt.json").write_text(json.dumps(receipt,indent=2)+"\n")
if __name__=="__main__":
    if "--self-test" in sys.argv:self_test()
    else:main()
