"""D2: fixed spatial/observer heldout relative-intensity transfer.
One ordinary MaxEnt-style baseline, one soft-mark mixture, one calibration.
All source and per-observation scores remain private.
"""
import sys,os
from pathlib import Path
from itertools import product
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
from scipy.optimize import minimize
from scipy.special import logsumexp
from analysis.v5 import part2_common_phenotype_niche as C
from analysis.v4 import native_introduced_opportunity as O
U,G,S,T,R,F,A,N=C.U,C.G,C.S,C.T,C.R,C.F,C.A,C.N
ROOT=A.ROOT
OUT=ROOT/"part2_spatial_marked_sdm_transfer"
PRIVATE=ROOT/"private"
EFF=PRIVATE/"nonfocal_effort_proxy.csv.gz"
MODELS=("background","U_N","M_N","M_R","U_I")
PAIRS=(("U_N","background"),("M_N","U_N"),("M_R","M_N"),("M_R","U_N"),("U_I","U_N"),("U_I","M_R"))
BACKGROUND=("area_WCVP","nonfocal_observer_proxy")
RIDGE=.1
CALIPER=float(A.CALIPER)
MAX_AXIS=float(A.MAX_AXIS)
H=.5
MIN_BG=200
TOL=1e-8

def normalize(w):
    w=np.asarray(w,float);s=w.sum()
    assert s>0 and (w>=0).all() and np.isfinite(w).all()
    return w/s

def geo_fold(f):
    b=R.block(f)
    return np.array([S.stable_seed("D2_geography",int(k))%3 for k in b],int)

def observer_fold(f):
    u,ix=np.unique(f.user_id.astype(str).to_numpy(),return_inverse=True)
    return np.array([S.M.fold(v) for v in u],int)[ix]

def weight(f,mode):
    return G.weight(f.user_id.astype(str).to_numpy(),mode)

def bgweight(f,mode):
    return normalize(f._area_weight.to_numpy(float)) if mode=="area_WCVP" else weight(f,"observer")

def supported(x,source):
    if len(x)==0:return np.zeros(0,bool)
    dist,ind=cKDTree(source).query(x,k=1)
    return (dist/np.sqrt(x.shape[1])<=CALIPER)&(np.abs(x-source[ind]).max(1)<=MAX_AXIS)

def features(x):
    x=np.asarray(x,float)
    z=np.column_stack((x,x*x))
    assert np.isfinite(z).all()
    return z

def objective(beta,bg,logw,mu):
    eta=bg@beta+logw
    z=logsumexp(eta);p=np.exp(eta-z)
    val=z-mu@beta+.5*RIDGE*(beta@beta)
    grad=p@bg-mu+RIDGE*beta
    return float(val),grad

def fit(x,w,bg,bw):
    w=normalize(w);bw=normalize(bw);logw=np.log(bw)
    mu=w@x
    res=minimize(objective,np.zeros(x.shape[1]),args=(bg,logw,mu),jac=True,
        method="L-BFGS-B",options=dict(maxiter=4000,gtol=1e-8,ftol=1e-14,maxls=50))
    val,grad=objective(res.x,bg,logw,mu)
    gap=float(np.max(np.abs(grad)))
    if not np.isfinite(val) or gap>3e-5:raise ValueError("convex_fit_gate")
    z=float(logsumexp(bg@res.x+logw))
    return res.x,z,gap

def lognorm(x,beta,bw):
    return logsumexp(x@beta+np.log(normalize(bw))[:,None],axis=0)

def score(eta,beta_bg,bw):
    z=logsumexp(beta_bg+np.log(normalize(bw)))
    v=eta-z
    assert np.isfinite(v).all()
    np.testing.assert_allclose(np.dot(normalize(bw),np.exp(beta_bg-z)),1.,atol=TOL)
    return v

def anchors(y):
    q=np.quantile(y,[.25,.75],axis=0)
    return np.array(list(product(*[q[:,j] for j in range(3)])))

def membership(y,a):
    v=-.5*np.sum((y[:,None,:]-a[None,:,:])**2,axis=2)/H**2
    p=np.exp(v-logsumexp(v,axis=1)[:,None])
    np.testing.assert_allclose(p.sum(1),1.,atol=TOL)
    return p

def enough(f,train):
    if train:return len(f)>=100 and f.user_id.nunique()>=20 and len(np.unique(R.block(f)))>=2
    return len(f)>=20 and f.user_id.nunique()>=10

def describe(row,label,f,background=False):
    row[label+"_records"]=len(f)
    row[label+"_blocks"]=len(np.unique(R.block(f))) if len(f) else 0
    if not background or "user_id" in f:row[label+"_observers"]=int(f.user_id.nunique())

def model_fit(meta,name,x,w,bg,bw,out,component=-1,ess=(np.nan,np.nan)):
    try:
        beta,z,gap=fit(x,w,bg,bw)
        out["fit"].append(dict(**meta,model=name,component=component,status="ok",gradient_max=gap,
                              record_ESS=ess[0],observer_ESS=ess[1]))
        return beta,z
    except ValueError as e:
        if str(e)!="convex_fit_gate":raise
        out["fit"].append(dict(**meta,model=name,component=component,status=str(e),gradient_max=np.nan,
                              record_ESS=ess[0],observer_ESS=ess[1]))
        return None

def fold_fit(sp,sn,si,bn,bi,background,mode,k,h,scores,out):
    meta=dict(species=sp,background=background,weight=mode,fold=k,observer_half=h)
    row=dict(**meta,status="insufficient_source_or_target")
    gfN=geo_fold(sn);gfI=geo_fold(si);hfN=observer_fold(sn);hfI=observer_fold(si)
    tr=sn.loc[(gfN!=k)&(hfN!=h)]
    cal=si.loc[(gfI!=k)&(hfI!=h)]
    ix=np.flatnonzero((gfI==k)&(hfI==h));te=si.iloc[ix]
    for f in (tr,cal):
        assert not np.intersect1d(f.user_id.astype(str).to_numpy(),te.user_id.astype(str).to_numpy()).size
        assert not np.intersect1d(R.block(f),R.block(te)).size
    Nbg=bn.loc[geo_fold(bn)!=k]
    Cbg=bi.loc[geo_fold(bi)!=k]
    Tbg=bi.loc[geo_fold(bi)==k]
    if background!="area_WCVP":
        Nbg=Nbg.loc[observer_fold(Nbg)!=h];Cbg=Cbg.loc[observer_fold(Cbg)!=h];Tbg=Tbg.loc[observer_fold(Tbg)!=h]
        for f in (Nbg,Cbg,Tbg):
            assert not np.intersect1d(f.user_id.astype(str).to_numpy(),te.user_id.astype(str).to_numpy()).size
    for label,f,isbg in (("native_train",tr,False),("target_calibration",cal,False),("target_test",te,False),
        ("native_background",Nbg,True),("calibration_background",Cbg,True),("test_background",Tbg,True)):
        describe(row,label,f,isbg)
    if not enough(tr,True) or not enough(te,False) or min(len(Nbg),len(Tbg))<MIN_BG:
        out["support"].append(row);return
    cols=list(A.AXES)
    a=tr[cols].to_numpy(float);mu=a.mean(0);sd=a.std(0)
    if (sd<=1e-9).any():
        row["status"]="constant_native_training_axis";out["support"].append(row);return
    def scale(f):return (f[cols].to_numpy(float)-mu)/sd
    x=scale(tr);bg=scale(Nbg)
    masks=[supported(scale(f),bg) for f in (cal,te,Cbg,Tbg)]
    c,t,bc,bt=masks
    # Stricter occupied-climate support is a diagnostic, not a new model choice.
    row["test_native_occupied_analogue_records"]=int(supported(scale(te),x).sum())
    row["calibration_native_occupied_analogue_records"]=int(supported(scale(cal),x).sum())
    cal=cal.iloc[np.flatnonzero(c)];te=te.iloc[np.flatnonzero(t)];ix=ix[t]
    Cbg=Cbg.iloc[np.flatnonzero(bc)];Tbg=Tbg.iloc[np.flatnonzero(bt)]
    for label,f,isbg in (("analogue_calibration",cal,False),("analogue_test",te,False),
                         ("analogue_calibration_background",Cbg,True),("analogue_test_background",Tbg,True)):
        describe(row,label,f,isbg)
    if not enough(te,False) or len(Tbg)<MIN_BG:
        row["status"]="insufficient_native_analogue_test";out["support"].append(row);return
    X=features(x);BG=features(bg);Q=features(scale(te));BTest=features(scale(Tbg))
    w=weight(tr,mode);bw=bgweight(Nbg,background);tw=bgweight(Tbg,background)
    scores[ix,0]=0.
    result=model_fit(meta,"U_N",X,w,BG,bw,out,ess=C.ess(w,tr.user_id.astype(str).to_numpy()))
    if result is not None:
        beta,z=result
        scores[ix,1]=score(Q@beta,BTest@beta,tw)
    cal_ok=enough(cal,True) and len(Cbg)>=MIN_BG
    if cal_ok:
        ca=features(scale(cal));Bcal=features(scale(Cbg));cw=weight(cal,mode);cbw=bgweight(Cbg,background)
        result=model_fit(meta,"U_I",ca,cw,Bcal,cbw,out,ess=C.ess(cw,cal.user_id.astype(str).to_numpy()))
        if result is not None:
            beta,z=result;scores[ix,4]=score(Q@beta,BTest@beta,tw)
    row["status"]="unmarked_evaluated" if np.isfinite(scores[ix,1]).all() else "native_fit_failed"
    # Fixed native soft anchors, not hard morph assignments or exact C balancing.
    y=tr[R.cols()].to_numpy(float);ym=y.mean(0);ys=y.std(0)
    if (ys<=1e-9).any():
        out["support"].append(row);return
    y=(y-ym)/ys;anc=anchors(y);p=membership(y,anc);pi=w@p
    betas=[];zs=[]
    for j in range(p.shape[1]):
        v=normalize(w*p[:,j]);e=C.ess(v,tr.user_id.astype(str).to_numpy())
        if e[0]<20-TOL or e[1]<10-TOL:
            out["fit"].append(dict(**meta,model="M_N",component=j,status="insufficient_component_ESS",
                                   gradient_max=np.nan,record_ESS=e[0],observer_ESS=e[1]))
            break
        result=model_fit(meta,"M_N",X,v,BG,bw,out,component=j,ess=e)
        if result is None:break
        beta,z=result;betas.append(beta);zs.append(z)
    if len(betas)!=p.shape[1]:
        row["status"]="marked_source_gate";out["support"].append(row);return
    beta=np.stack(betas,axis=1);z=np.asarray(zs);ln=np.log(pi)-z
    def mix(f,coeff):return logsumexp(f@beta+coeff[None,:],axis=1)
    scores[ix,2]=score(mix(Q,ln),mix(BTest,ln),tw)
    row["status"]="native_marked_evaluated"
    if cal_ok:
        pcal=membership((cal[R.cols()].to_numpy(float)-ym)/ys,anc)
        pi_cal=cw@pcal
        zcal=lognorm(Bcal,beta,cbw)
        pred_log=ln+zcal;pred_log-=logsumexp(pred_log)
        pred=np.exp(pred_log)
        # Native intensity equals recipient-availability-implied mixture up to a constant.
        old=mix(Q,ln);equiv=mix(Q,pred_log-zcal)
        np.testing.assert_allclose(old-old[0],equiv-equiv[0],atol=TOL)
        if (pi_cal>0).all():
            lc=np.log(pi_cal)-zcal
            scores[ix,3]=score(mix(Q,lc),mix(BTest,lc),tw)
            row["status"]="marked_calibration_evaluated"
            row["calibration_soft_mark_TV"]=float(.5*np.abs(pred-pi_cal).sum())
            for j in range(len(pi)):
                out["composition"].append(dict(**meta,component=j,native_mass=pi[j],
                    availability_implied_calibration_mass=pred[j],observed_calibration_mass=pi_cal[j]))
    out["support"].append(row)

def aggregate(meta,si,scores,out):
    kf=geo_fold(si);hf=observer_fold(si);n=len(si)
    for k,h in [(-1,-1)]+list(product(range(3),range(2))):
        sel=np.ones(n,bool) if k<0 else (kf==k)&(hf==h)
        common=sel&np.isfinite(scores).all(1)
        for roster,base in (("own_or_pair",sel),("all_models_common",common)):
            for i,name in enumerate(MODELS):
                ix=base&np.isfinite(scores[:,i])
                if not ix.any():continue
                g=si.loc[ix];w=weight(g,meta["weight"])
                out["scores"].append(dict(**meta,fold=k,observer_half=h,roster=roster,model=name,
                    original_test_records=int(sel.sum()),scored_records=len(g),scored_observers=g.user_id.nunique(),
                    scored_blocks=len(np.unique(R.block(g))),mean_log_relative_density=float(w@scores[ix,i])))
            for name,ref in PAIRS:
                i,j=MODELS.index(name),MODELS.index(ref)
                ix=base&np.isfinite(scores[:,i])&np.isfinite(scores[:,j])
                if not ix.any():continue
                g=si.loc[ix];w=weight(g,meta["weight"])
                a=float(w@scores[ix,i]);b=float(w@scores[ix,j])
                out["gains"].append(dict(**meta,fold=k,observer_half=h,roster=roster,model=name,reference=ref,
                    original_test_records=int(sel.sum()),scored_records=len(g),scored_observers=g.user_id.nunique(),
                    scored_blocks=len(np.unique(R.block(g))),model_score=a,reference_score=b,gain=a-b))

def prepare_effort():
    raw=O.decrypt_checked((PRIVATE/"original-metadata.aesgcm").read_bytes(),
        os.environ["AZAMI_METADATA_KEY"],O.ORIGINAL_SEALED_SHA,O.ORIGINAL_SHA,O.ORIGINAL_AAD)
    auth=O.authority_source((PRIVATE/"authority350.zip").read_bytes())
    p=O.source_photos(raw);del raw
    d=O.source_roster(p,auth);del p
    keep=d.eligibility_reason.isin(["include","range_introduced"])&d.accepted_key.notna()
    keep&=~d.accepted_key.isin([206745077,206739917])
    keep&=~d.taxon_name.isin(O.TARGET)&~d.accepted_name.isin(O.TARGET)
    keep&=d.user_id.notna()&d.user_id.astype(str).str.strip().ne("")
    e=d.loc[keep,["obs_id","user_id","latitude","longitude","tdwg_level3_code","tdwg1"]].copy()
    assert e.obs_id.is_unique and len(e)>0
    e.to_csv(EFF,index=False,compression="gzip")
    print("Nonfocal wild target-group source rows (pre-climate):",len(e),flush=True)

def self_test():
    rng=np.random.default_rng(1);x=features(rng.normal(size=(250,5)));bg=features(rng.normal(size=(600,5)))
    w=np.ones(len(x))/len(x);b=np.ones(len(bg))/len(bg)
    beta,z,gap=fit(x,w,bg,b);assert gap<3e-5
    np.testing.assert_allclose(np.dot(b,np.exp(score(bg@beta,bg@beta,b))),1.,atol=TOL)
    p=membership(rng.normal(size=(250,3)),anchors(rng.normal(size=(250,3))))
    pi=w@p;B=np.tile(beta[:,None],(1,p.shape[1]))
    eta=logsumexp(x@B+np.log(pi)[None,:]-z,axis=1)
    np.testing.assert_allclose(eta,x@beta-z,atol=TOL)
    zcal=lognorm(bg,B,b);ln=np.log(pi)-z
    lc=ln+zcal;lc-=logsumexp(lc)
    equiv=logsumexp(x@B+lc[None,:]-zcal,axis=1)
    np.testing.assert_allclose(eta-eta[0],equiv-equiv[0],atol=TOL)
    print("PASS relative-intensity normalization, soft mark mixture and calibration identity",flush=True)

def main():
    OUT.mkdir(parents=True,exist_ok=True);T.OUT=OUT
    auth=A.authority_source((PRIVATE/"authority350.zip").read_bytes())
    wild=pd.read_csv(PRIVATE/"focal_wild.csv.gz",dtype={"obs_id":str,"user_id":str},low_memory=False)
    assert len(wild)==297622 and wild.obs_id.is_unique and wild.user_id.notna().all()
    eff=pd.read_csv(EFF,dtype={"obs_id":str,"user_id":str,"tdwg_level3_code":str},low_memory=False)
    assert eff.obs_id.is_unique and not np.intersect1d(eff.obs_id,wild.obs_id).size
    land=A.background_mesh(auth)
    # Extract original CHELSA pixels once for both authenticated raw cohorts.
    n=len(wild);allcoords=pd.concat((wild[["latitude","longitude"]],eff[["latitude","longitude"]]),ignore_index=True)
    allcoords,land,_=A.apply_original_five_CHELSA(allcoords,land,source_meta=Path("analysis/v4/environment_source_metadata.json"),work=PRIVATE/"rasters")
    wild[list(A.AXES)]=allcoords.iloc[:n][list(A.AXES)].to_numpy(float)
    eff[list(A.AXES)]=allcoords.iloc[n:][list(A.AXES)].to_numpy(float)
    eff=eff.dropna(subset=list(A.AXES));del allcoords
    wild["_cell"]=A.angular_cells(wild.latitude,wild.longitude)
    ref_ids=wild.sort_values("obs_id").drop_duplicates(["taxon_name","range_state","_cell","user_id"]).obs_id
    assert len(ref_ids)==144178
    measured=A.load_three_axis(PRIVATE/"original-measured.csv.gz")
    wild=wild.drop(columns=[k for k in measured if k!="obs_id"],errors="ignore").merge(measured,on="obs_id",how="left",validate="one_to_one")
    out={k:[] for k in ("cohort","support","fit","composition","scores","gains")}
    total=0
    for sp,g in wild.groupby("taxon_name",sort=True):
        env,_=N._background_species_audit(auth,land.dropna(subset=list(N.VARIABLES)),sp,land)
        sn,si,lab,x,t=T.cohort(sp,g.sort_values("obs_id",kind="stable"),env,ref_ids)
        total+=len(sn)+len(si)
        bn=env[env._range.eq("native")].reset_index(drop=True);bi=env[env._range.eq("introduced")].reset_index(drop=True)
        # Use the authority's allowed TDWG code set, not recipient occurrence-derived buffers.
        en=eff[eff.tdwg_level3_code.isin(set(bn.TDWG_code))].reset_index(drop=True)
        ei=eff[eff.tdwg_level3_code.isin(set(bi.TDWG_code))].reset_index(drop=True)
        out["cohort"].append(dict(species=sp,native_joint=len(sn),introduced_joint=len(si),all_wild=len(g),
            native_area_points=len(bn),introduced_area_points=len(bi),native_nonfocal_points=len(en),introduced_nonfocal_points=len(ei)))
        for background,b0,b1 in (("area_WCVP",bn,bi),("nonfocal_observer_proxy",en,ei)):
            for mode in U.MODES:
                scores=np.full((len(si),len(MODELS)),np.nan)
                for k,h in product(range(3),range(2)):
                    fold_fit(sp,sn,si,b0,b1,background,mode,k,h,scores,out)
                aggregate(dict(species=sp,background=background,weight=mode),si,scores,out)
                print(sp,background,mode,"finite test records",dict(zip(MODELS,np.isfinite(scores).sum(0).tolist())),flush=True)
        for key,rows in out.items():
            d=pd.DataFrame(rows)
            assert not set(d)&{"obs_id","user_id","latitude","longitude","coordinate","siteid"}
            d.to_csv(OUT/(key+".csv"),index=False)
    assert total==161089
    d=pd.DataFrame(out["gains"]);v=pd.DataFrame(out["support"])
    np.testing.assert_allclose(d.gain,d.model_score-d.reference_score,atol=TOL)
    assert len(v)==48
    T.receipt("receipt",dict(status="COMPLETE",cohort=total,nonfocal_complete=len(eff),fold_rows=len(v),
         ridge=RIDGE,feature_set="native-training standardized five annual axes and squares",
         caliper=CALIPER,max_axis=MAX_AXIS,backgrounds=BACKGROUND,soft_anchors=8,
         no_test_occurrence_buffer=True,disjoint_geography_observers=True,
         relative_intensity_not_absolute_occupancy=True,aggregate_only=True,no_pvalues=True))
    print(d[(d.fold==-1)&(d.roster=="all_models_common")][["species","background","weight","model","reference","scored_records","gain"]].to_string(index=False),flush=True)

if __name__=="__main__":
    if "--self-test" in sys.argv:self_test()
    elif "--prepare-effort" in sys.argv:prepare_effort()
    else:main()
