"""One fixed out-of-region/out-of-observer validation of a continuous
phenotype-repertoire reweighting rule.

Reference in each evaluation stratum: local introduced analogous-climate
observations from the OTHER observer half. Learn the six pre-existing
linear/quadratic terms from OTHER geographic blocks and OTHER observer half.
No novel observations in the evaluation block enter fitting. Compare a
fixed empirical Gaussian KDE reference to the same centers with changed
weights. This is a predictive representation audit, NOT measured fitness,
native-to-introduced ancestry or a test of causal selection.
"""
import json,sys
import numpy as np
import pandas as pd
from scipy.optimize import minimize
from scipy.special import logsumexp
from scipy.spatial.distance import cdist
from analysis.v5 import part2_flowering_domain_transfer as T
C,E,F,R,D,A,N,P,V=T.C,T.E,T.F,T.R,T.D,T.A,T.N,T.P,T.V
OUT=A.ROOT/"part2_reweight_validation"
SEED=20261209
RIDGE=4.0  # fixed, same nominal penalty as earlier curve-mechanism model
H=F.H
MIN_USERS=E.MIN_USERS
NAMES=tuple(P.NAMES)
TERMS=tuple(t+"_linear" for t in NAMES)+tuple(t+"_quadratic" for t in NAMES)
SCORES=("logscore","mse","all_marginal_brier","all_pair_brier","low_chroma_brier")

def features(y):
    return np.column_stack((y,y*y))

def log_weights(phi,w,beta):
    a=np.log(w)+phi@beta
    return a-logsumexp(a)

def objective(beta,groups):
    # Convex moment-based exponential tilt (not the smoothed KDE likelihood).
    # Each training stratum contributes equal mass, observers equal within class.
    loss=RIDGE*.5*float(beta@beta);grad=RIDGE*beta.copy()
    for phi,w,m in groups:
        a=np.log(w)+phi@beta;z=logsumexp(a)
        loss+=z-float(beta@m)
        grad+=np.exp(a-z)@phi-m
    return loss,grad

def fit(groups):
    if not groups:raise ValueError("no training strata")
    q=minimize(objective,np.zeros(6),args=(groups,),jac=True,method="L-BFGS-B",
        options={"maxiter":1000,"gtol":1e-8,"ftol":1e-12,"maxcor":10})
    value,grad=objective(q.x,groups)
    gap=float(grad@grad/(2*RIDGE*len(groups)))
    if not np.isfinite(value) or not np.isfinite(gap) or gap>1e-7:
        raise RuntimeError("TILT_CONVEX_CERTIFICATE_FAILED "+str(gap))
    return q.x,dict(iterations=int(q.nit),gradient_gap_per_stratum=gap,converged=bool(q.success),
                    objective_per_stratum=float(value/len(groups)))

def logdensity(source,target,lw):
    out=np.empty(len(target));c=source.shape[1]*np.log(H*np.sqrt(2*np.pi))
    step=max(16,min(256,2000000//len(source)))
    for j in range(0,len(target),step):
        d=cdist(target[j:j+step],source,"sqeuclidean")
        d*=(-.5/H**2);d+=lw[None,:]
        out[j:j+step]=c-logsumexp(d,axis=1)
    return out

def score(source,target,lw,cut):
    w=np.exp(lw);p=C.profiles(source,cut);obs=C.profiles(target,cut)
    mu=w@p
    b=(obs[:,3:]-mu[3:])**2
    return np.column_stack((logdensity(source,target,lw),
           np.mean((target-mu[:3])**2,axis=1),b[:,:9].mean(1),
           b[:,9:].mean(1),b[:,T.LOW]))

def validate(sp,si,lab,y,cut,out,seed):
    f,ll,g,keep=P.local_design(si,lab);z=y[keep]
    users=f.user_id.to_numpy();fold=E.obs_fold(users);bl=R.block(f)
    u=np.unique(g);data={}
    for s in u:
        ix=(g==s)
        counts=np.array([[len(np.unique(users[ix&(ll==k)&(fold==h)]))
            for h in (0,1)] for k in (0,1)])
        if counts.min()<MIN_USERS:continue
        k=int(bl[ix][0]);assert np.all(bl[ix]==k)
        data[s]=dict(block=k,idx=ix,users=counts)
    nstrata=len(data);nblocks=len(set(d["block"] for d in data.values()))
    expected={"Cirsium arvense":(7,7),"Cirsium vulgare":(12,11)}
    assert (nstrata,nblocks)==expected[sp],("observer support drift",sp,nstrata,nblocks)
    out["coverage"].append(dict(species=sp,original_strata=len(u),eligible_strata=nstrata,
        eligible_blocks=nblocks,original_records=len(f),eligible_records=int(sum(d["idx"].sum() for d in data.values())),
        min_users_per_class_observer_fold=MIN_USERS))
    # Fit once per excluded geographic block x observer half; targets in the
    # other observer half are absent from ALL model training strata.
    rows=[]
    for k in sorted(set(d["block"] for d in data.values())):
        for h in (0,1):
            groups=[]
            for s,d in data.items():
                if d["block"]==k:continue
                a=d["idx"]&(ll==0)&(fold!=h);b=d["idx"]&(ll==1)&(fold!=h)
                wa,wb=E.weights(users[a]),E.weights(users[b])
                groups.append((features(z[a]),wa,wb@features(z[b])))
            beta,cert=fit(groups)
            out["diagnostics"].append(dict(species=sp,heldout_block_index=sorted(set(d["block"] for d in data.values())).index(k),
                observer_fold=h,training_strata=len(groups),**cert,
                **{t:float(v) for t,v in zip(TERMS,beta)}))
            for s,d in data.items():
                if d["block"]!=k:continue
                ref=d["idx"]&(ll==0)&(fold!=h)
                a=z[ref];wa=E.weights(users[ref])
                lw0=np.log(wa);lw1=log_weights(features(a),wa,beta)
                assert np.isclose(np.exp(lw1).sum(),1)
                values={}
                for c in (0,1):
                    test=d["idx"]&(ll==c)&(fold==h)
                    assert not set(users[ref])&set(users[test])
                    wt=E.weights(users[test])
                    v0=wt@score(a,z[test],lw0,cut)
                    v1=wt@score(a,z[test],lw1,cut)
                    values[c]=(v0,v1,v0-v1)
                    out["heldout_counts"].append(dict(species=sp,heldout_block_index=sorted(set(d0["block"] for d0 in data.values())).index(k),
                        observer_fold=h,climate_class=c,reference_records=int(ref.sum()),test_records=int(test.sum()),
                        reference_observers=len(np.unique(users[ref])),test_observers=len(np.unique(users[test])),
                        baseline_ess=float(1/(wa@wa)),tilted_ess=float(1/np.sum(np.exp(lw1)**2))))
                rows.append(dict(stratum=s,block=k,fold=h,values=values))
    # Equal observer-fold, equal stratum, matched geographic-block bootstrap.
    aggregate=[]
    for s,d in data.items():
        a=[v for v in rows if v["stratum"]==s]
        assert len(a)==2
        v=np.stack([np.stack([q["values"][k] for k in (0,1)]) for q in a]).mean(0)
        aggregate.append((d["block"],v))
    blocks=np.array([k for k,_ in aggregate]);v=np.stack([q for _,q in aggregate])
    for c,scope in ((0,"analogous_negative_control"),(1,"novel")):
        for m,name in enumerate(("unweighted_local_reference","reweighted_local_reference","unweighted_minus_reweighted")):
            for j,metric in enumerate(SCORES):
                out["scores"].append(dict(species=sp,scope=scope,model=name,metric=metric,
                    strata=nstrata,**E.estimate(v[:,c,m,j],blocks,np.ones(nstrata),seed)))
    for j,metric in enumerate(SCORES):
        delta=v[:,1,2,j]-v[:,0,2,j]
        out["scores"].append(dict(species=sp,scope="novel_minus_analogous_gain",model="specificity",metric=metric,
            strata=nstrata,**E.estimate(delta,blocks,np.ones(nstrata),seed)))
    print(sp,"continuous reweight validation complete",nstrata,nblocks,flush=True)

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
    cut=np.quantile(ta,[.2,.8],axis=0)
    validate(sp,si,lab,tb,cut,out,SEED+1000*i)

def self_test():
    rng=np.random.default_rng(4);y=rng.normal(size=(1000,3));phi=features(y)
    w=np.ones(len(y))/len(y);beta=np.array([.7,0.,0.,-.1,0.,0.])
    wt=np.exp(log_weights(phi,w,beta));m=wt@phi
    groups=[(phi,w,m)]*30
    x=rng.normal(scale=.1,size=6);_,grad=objective(x,groups);eps=1e-6
    eye=np.eye(6);numeric=np.array([(objective(x+eps*e,groups)[0]-objective(x-eps*e,groups)[0])/(2*eps) for e in eye])
    np.testing.assert_allclose(grad,numeric,atol=1e-6)
    bh,cert=fit(groups);assert bh[0]>0 and cert["gradient_gap_per_stratum"]<=1e-7
    test=y[rng.choice(len(y),3000,p=wt)]+rng.normal(scale=H,size=(3000,3))
    cut=np.quantile(y,[.2,.8],axis=0)
    assert score(y,test,np.log(w),cut)[:,0].mean()>score(y,test,log_weights(phi,w,bh),cut)[:,0].mean()
    np.testing.assert_allclose(logdensity(y,test[:25],np.log(w)),T.logscore(y,test[:25],w),atol=1e-10)
    print("PASS convex tilt gradient/certificate, known synthetic reweighting, continuous KDE identity",flush=True)

def main():
    OUT.mkdir(parents=True,exist_ok=True)
    auth=A.authority_source((A.ROOT/"private/authority350.zip").read_bytes())
    wild=pd.read_csv(A.ROOT/"private/focal_wild.csv.gz",dtype={"obs_id":str,"user_id":str},low_memory=False)
    assert len(wild)==297622 and wild.obs_id.is_unique and wild.user_id.notna().all()
    wild["_cell"]=A.angular_cells(wild.latitude,wild.longitude)
    ref_ids=wild.sort_values("obs_id").drop_duplicates(["taxon_name","range_state","_cell","user_id"]).obs_id
    assert len(ref_ids)==144178
    land=A.background_mesh(auth)
    wild,land,_=A.apply_original_five_CHELSA(wild,land,source_meta=T.Path("analysis/v4/environment_source_metadata.json"),work=A.ROOT/"private/rasters")
    measured=A.load_three_axis(A.ROOT/"private/original-measured.csv.gz")
    wild=wild.drop(columns=[c for c in measured if c!="obs_id"],errors="ignore").merge(measured,on="obs_id",how="left",validate="one_to_one")
    out={k:[] for k in ("coverage","diagnostics","heldout_counts","scores")}
    for i,(sp,f) in enumerate(wild.groupby("taxon_name",sort=True)):
        env,_=N._background_species_audit(auth,land.dropna(subset=list(N.VARIABLES)),sp,land)
        species(sp,f.sort_values("obs_id",kind="stable"),env,ref_ids,out,i)
    for name,rows in out.items():
        d=pd.DataFrame(rows);assert not set(d)&{"obs_id","user_id","latitude","longitude","accepted_key","stratum","block"}
        d.to_csv(OUT/(name+".csv"),index=False)
        if name in ("coverage","scores"):print(name+"\n"+d.to_string(index=False),flush=True)
    receipt=dict(status="COMPLETE",source="authenticated S2",historical_support="original R4 and observer split replay",
        reference="local introduced analogue photos from non-test observer half in evaluation stratum",
        training="all other geographic blocks and non-test observer half; six additive linear/quadratic terms; equal strata",
        score="native standardized continuous joint KDE, h=.5, identical reference centers, weights only change",
        estimator="convex exponential moment tilt + ridge",ridge=RIDGE,minimum_users_per_class_observer_fold=MIN_USERS,
        negative_control="heldout local analogue observations; novelty-specific gain vs analogue gain",
        uncertainty="conditional target block bootstrap; <8 blocks no interval; no refit",
        no_causal_claim=True,no_new_p_values=True,no_model_or_penalty_search=True,aggregate_only=True)
    (OUT/"receipt.json").write_text(json.dumps(receipt,indent=2)+"\n")
if __name__=="__main__":
    if "--self-test" in sys.argv:self_test()
    else:main()
