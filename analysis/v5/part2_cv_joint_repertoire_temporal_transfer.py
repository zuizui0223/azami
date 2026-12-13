"""Fixed joint phenotype frequency transfer to disjoint observer-period panels."""
import hashlib,json,sys,shutil
from pathlib import Path
from zipfile import ZipFile
from itertools import product,combinations
import numpy as np
import pandas as pd
from scipy.optimize import minimize
from scipy.special import logsumexp,rel_entr
from analysis.v5 import part2_regional_environment_standardization as R
K,J,E,I,B,A,D,T,N,F,S=R.K,R.J,R.E,R.I,R.B,R.A,R.D,R.T,R.N,R.F,R.S
BASE,SHA,KEY,TOL,ECO_SHA,EPS=R.BASE,R.SHA,R.KEY,R.TOL,R.ECO_SHA,R.EPS
OUT=A.ROOT/"part2_cv_joint_repertoire_temporal_transfer"
COMP_SHA=R.COMP_SHA
REG_SHA="20a2546cda7c1f659d25a403b8240f6ccb9382d0cca882f7ce949746a94ec7e5"
OLD=None
ST=np.array(list(product(range(3),repeat=3)))
TRAITS=("chroma","angle","outline")
MODELS=("M0raw","M0smooth","chroma","angle","outline","main","pair")
FIT_MODELS=MODELS[2:]
X0=np.column_stack([ST[:,j]==k for j in range(3) for k in (0,2)]).astype(float)
XPAIR=np.column_stack([X0[:,2*i+a]*X0[:,2*j+b] for i,j in combinations(range(3),2) for a,b in product(range(2),repeat=2)])
FEATURES=np.column_stack([X0,XPAIR])
IND={t:np.arange(2*j,2*j+2) for j,t in enumerate(TRAITS)}
IND.update(main=np.arange(6),pair=np.arange(18))
FEAT_NAMES=[t+"_"+v for t in TRAITS for v in ("low","high")]+[TRAITS[i]+"_"+("low","high")[a]+"__"+TRAITS[j]+"_"+("low","high")[b] for i,j in combinations(range(3),2) for a,b in product(range(2),repeat=2)]
PROJ={"+".join(TRAITS[i] for i in idx):np.eye(3**len(idx))[np.ravel_multi_index(ST[:,idx].T,(3,)*len(idx))] for n in (1,2) for idx in combinations(range(3),n)}
LIM=np.log(10.);RIDGE=.005

def load_regional_reference():
    global OLD
    f=A.ROOT/"private/pr310_reference.zip"
    assert hashlib.sha256(f.read_bytes()).hexdigest()==REG_SHA
    with ZipFile(f) as z:
        assert z.testzip() is None
        rec=json.load(z.open("receipt.json"));assert rec["source"]==161089 and rec["rows"]["cells"]==423102
        OLD=pd.read_csv(z.open("cells.csv"),dtype={"region":str,"continent":str},float_precision="round_trip")
    OLD=OLD.set_index(KEY+["adjustment","panel","context","outcome","cell"]).sort_index()
    assert OLD.index.is_unique

def table(c,y,u,w,mask):
    ix=np.flatnonzero(mask&(w>0));ww=w[ix].astype(float)
    d=pd.DataFrame(dict(cell=c[ix],state=y[ix],u=u[ix],w=ww/ww.sum() if len(ix) else ww))
    if not len(d):return pd.DataFrame(columns=["mass","obs","ess"]+[f"s{k}" for k in range(27)],index=pd.Index([],name="cell"))
    a=d.groupby("cell",sort=True).w.sum().rename("mass")
    obs=d.groupby("cell").u.nunique().rename("obs")
    ow=d.groupby(["cell","u"]).w.sum().pow(2).groupby(level=0).sum()
    joint=d.groupby(["cell","state"]).w.sum().unstack(fill_value=0).reindex(columns=range(27),fill_value=0)
    joint.columns=[f"s{k}" for k in range(27)]
    out=pd.concat([a,obs,(a*a/ow).rename("ess"),joint],axis=1)
    np.testing.assert_allclose(out[[f"s{k}" for k in range(27)]].sum(1),a,atol=TOL,rtol=0)
    assert abs(a.sum()-1)<TOL and (out.ess<=out.obs+TOL).all()
    return out

def probs(t):
    return t[[f"s{k}" for k in range(27)]].to_numpy(float)/t.mass.to_numpy(float)[:,None]

def smooth(p,ess):
    return (p*ess[:,None]+1/27)/(ess[:,None]+1)

def predict(p,b,model):
    eta=np.log(p)+FEATURES[:,IND[model]]@b
    return np.exp(eta-logsumexp(eta,axis=1)[:,None])

def fit(p,q,w,model,ridge=RIDGE):
    x=FEATURES[:,IND[model]]
    def loss(b):
        eta=np.log(p)+x@b
        z=logsumexp(eta,axis=1)
        pred=np.exp(eta-z[:,None])
        return float(w@(z-q@(x@b))+.5*ridge*(b@b)),(w@(pred-q))@x+ridge*b
    # Term independent of b omitted. This is convex and no target test labels enter.
    opt=minimize(loss,np.zeros(x.shape[1]),method="L-BFGS-B",jac=True,bounds=[(-LIM,LIM)]*x.shape[1],options={"ftol":1e-13,"gtol":1e-9,"maxiter":1000})
    f,g=loss(opt.x)
    assert f<=loss(np.zeros(x.shape[1]))[0]+1e-9
    assert np.max(np.abs(opt.x-np.clip(opt.x-g,-LIM,LIM)))<2e-6,(model,opt.message)
    return opt.x

def score(q,p,w):
    a=w@q;b=w@p
    row=dict(brier=float(w@(1+(p*p).sum(1)-2*(q*p).sum(1))),
             conditional_TV=float(w@(.5*np.abs(q-p).sum(1))),
             marginal_TV=float(.5*np.abs(a-b).sum()),
             KL=float(w@rel_entr(q,p).sum(1)))
    assert row["marginal_TV"]<=row["conditional_TV"]+TOL
    for name,x in PROJ.items():
        r=q@x;s=p@x
        row[name+"_conditional_TV"]=float(w@(.5*np.abs(r-s).sum(1)))
        row[name+"_marginal_TV"]=float(.5*np.abs(w@(r-s)).sum())
        if name in TRAITS:row[name+"_high_residual"]=float(w@(r[:,2]-s[:,2]))
    return row

def replay310(meta,tabs,out):
    key=tuple(meta[k] for k in KEY+["adjustment"])
    err=0.;n=0
    for j,trait in enumerate(TRAITS):
        old=OLD.loc[key+(meta["panel"],meta["context"],trait)]
        levels=sorted(set().union(*(set(t.index) for t in tabs)))
        assert levels==sorted(old.index.tolist())
        old=old.reindex(levels)
        for name,t in zip(R.ARM,tabs):
            t=t.reindex(levels,fill_value=0)
            x=np.column_stack([t.mass,t.obs,t[[f"s{k}" for k in range(27)]].to_numpy()@PROJ[trait]])
            z=old[[name+"_mass",name+"_observers"]+[name+f"_joint_{k}" for k in range(3)]].to_numpy(float)
            err=max(err,float(np.abs(x-z).max(initial=0)));n+=x.size
    assert err<1e-9,(meta,err)
    out["replay310"].append(dict(**meta,numeric_checks=n,max_error=err))

def evaluate(meta,tabs,out,broad=None):
    models=list(MODELS)
    fine=meta["context"]=="soil_habitat_3x3_pc3"
    if fine:models+=["broad_"+v for v in ("chroma","main","pair")]
    levels=sorted(set.intersection(*[set(t.index[(t.obs>=10)&~t.index.str.contains("UNKNOWN")]) for t in tabs]))
    a=[t.reindex(levels) for t in tabs]
    mass=np.minimum.reduce([t.mass.to_numpy(float) for t in a]) if levels else np.array([])
    row=dict(**meta,status="insufficient_common_support",eligible_cells=len(levels),shared_mass=float(mass.sum()))
    for label,t in zip(("native_train","introduced_train","native_test","introduced_test"),a):row[label+"_retained"]=float(t.mass.sum())
    if len(levels)<3 or mass.sum()<=EPS:
        out["scores"].append(row);out["models"].extend(dict(**meta,model=m,status=row["status"]) for m in models)
        return {}
    w=mass/mass.sum()
    p0,q0,p1,q1=[probs(t) for t in a]
    p=smooth(p0,a[0].ess.to_numpy(float));pt=smooth(p1,a[2].ess.to_numpy(float))
    row.update(status="descriptive",raw_train_joint_support_gap=float(w@np.where(p0==0,q0,0).sum(1)),
        raw_test_joint_support_gap=float(w@np.where(p1==0,q1,0).sum(1)))
    out["scores"].append(row)
    fitset={m:fit(p,q0,w,m) for m in FIT_MODELS}
    preds={"M0raw":p1,"M0smooth":pt}
    for m,b in fitset.items():
        preds[m]=predict(pt,b,m)
        for k,x in zip(IND[m],b):
            out["coefficients"].append(dict(**meta,model=m,term=FEAT_NAMES[k],coefficient=float(x),boundary=bool(abs(x)>=LIM-1e-7)))
    if fine and broad:
        for m in ("chroma","main","pair"):preds["broad_"+m]=predict(pt,broad[m],m)
    for m in models:
        if m not in preds:out["models"].append(dict(**meta,model=m,status="broad_fit_unavailable"));continue
        pp=preds[m]
        np.testing.assert_allclose(pp.sum(1),1.,atol=TOL,rtol=0)
        out["models"].append(dict(**meta,model=m,status="descriptive",**score(q1,pp,w)))
    for j,c in enumerate(levels):
        for k in range(27):
            z=dict(**meta,cell=c,state=k,weight_common=float(w[j]),native_train=float(p0[j,k]),introduced_train=float(q0[j,k]),
                   native_test=float(p1[j,k]),introduced_test=float(q1[j,k]),native_train_ESS=float(a[0].ess.iloc[j]),native_test_ESS=float(a[2].ess.iloc[j]))
            z.update({m:float(v[j,k]) for m,v in preds.items()});out["states"].append(z)
    return fitset

def standardize(meta,arms,frames,users,bio,out):
    assert tuple(B.TRAITS)==TRAITS
    weights=[a["w"] for a in arms];u=[np.asarray(v,str) for v in users]
    comp=[f.component.to_numpy(str) for f in frames]
    yr=[pd.to_datetime(f.observed_on,format="mixed",errors="coerce",utc=True).dt.year.to_numpy(float) for f in frames]
    base=[R.combine(f.biocode.to_numpy(str),b) for f,b in zip(frames,bio)]
    soil=[f.soil_class.to_numpy(str) for f in frames];h3=[f.habitat_3x3.to_numpy(str) for f in frames];h9=[f.habitat_9x9.to_numpy(str) for f in frames]
    pc=R.pc_bins(arms)
    ctx=(base,[R.combine(a,b,c) for a,b,c in zip(base,soil,h3)],[R.combine(a,b,c) for a,b,c in zip(base,soil,h9)],
         [R.combine(a,b,c,d) for a,b,c,d in zip(base,soil,h3,pc)])
    state=[np.asarray(a["state"],int) for a in arms]
    for a,y in zip(arms,state):np.testing.assert_array_equal(ST[y],a["labels"])
    side=(0,1,1)
    for panel in R.PANELS:
        ym=[np.ones(len(y),bool) if panel=="all_years" else (y>=2018)&(y<=2021) if panel=="2018_2021" else (y>=2022)&(y<=2025) for y in yr]
        masks=[(comp[i]==v)&ym[i]&(weights[i]>0) for i,v in zip(side,R.ARM)]
        for context,c in zip(R.CONTEXTS,ctx):
            tabs=[table(c[i],state[i],u[i],weights[i],m) for i,m in zip(side,masks)]
            replay310(dict(**meta,panel=panel,context=context),tabs,out)
    half=[K.hashes(v,"cv_joint_repertoire_observer_v1")%2 for v in u]
    periods=[[(y>=2018)&(y<=2021),(y>=2022)&(y<=2025)] for y in yr]
    for trainperiod in (0,1):
        for trainhalf in (0,1):
            sides=(0,1,0,1)
            masks=[(comp[i]==("N001" if i==0 else "I001"))&(weights[i]>0)&periods[i][trainperiod if j<2 else 1-trainperiod]&(half[i]==(trainhalf if j<2 else 1-trainhalf)) for j,i in enumerate(sides)]
            assert not (set(u[0][masks[0]])|set(u[1][masks[1]]))&(set(u[0][masks[2]])|set(u[1][masks[3]]))
            broad=None
            for context,c in zip(R.CONTEXTS,ctx):
                tabs=[table(c[i],state[i],u[i],weights[i],m) for i,m in zip(sides,masks)]
                co=evaluate(dict(**meta,context=context,train_period=("early","late")[trainperiod],train_half=trainhalf),tabs,out,broad)
                if context=="soil_habitat_3x3":broad=co

def self_test():
    R.self_test()
    rng=np.random.default_rng(1985)
    for m in FIT_MODELS:
        p=rng.dirichlet(np.ones(27),size=24);w=rng.dirichlet(np.ones(24))
        b=rng.uniform(-.3,.3,len(IND[m]));q=predict(p,b,m)
        c=fit(p,q,w,m,ridge=0.)
        np.testing.assert_allclose(predict(p,c,m),q,atol=2e-6,rtol=0)
        assert score(q,q,w)["conditional_TV"]<1e-12
    c=np.repeat(["B4:0","B4:1","B5:1"],40)
    y=np.arange(len(c))%27;u=np.arange(len(c)).astype(str);w=np.ones(len(c))/len(c)
    t=table(c,y,u,w,np.ones(len(c),bool))
    out={k:[] for k in ("scores","models","states","coefficients")}
    models=evaluate({"context":"soil_habitat_3x3"},[t,t,t,t],out)
    assert len(models)==5 and len(out["models"])==7 and len(out["states"])==81
    evaluate({"context":"soil_habitat_3x3_pc3"},[t,t,t,t],out,models)
    assert len(out["models"])==17 and len(out["states"])==162
    evaluate({"context":"soil_habitat_3x3"},[t.iloc[:0],t,t,t],out)
    assert out["scores"][-1]["status"]=="insufficient_common_support"
    print("PASS joint known shifts, projected scores, broad transfer and unsupported case",flush=True)

def main():
    self_test();K.load_prior();R.load_component_reference();load_regional_reference()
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
    prior=E.prior_tables()
    eco,source=E.load_ecoregions()
    assert source['sha256']==ECO_SHA
    I.infer=K.analyze
    R.standardize=standardize
    K.replay_and_calibrate=R.replay_and_standardize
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
    # Climate inputs have already been sampled into memory; discard only the disposable raster cache.
    shutil.rmtree(A.ROOT/"private/rasters",ignore_errors=True)
    path,lc=F.prepared()
    grids,soil_receipt=J.soil_prepared()
    total=0;out={k:[] for k in ("component_replay","scores","models","states","coefficients","replay310","replay","joint_replay","eco_coverage")};replays=[]
    for sp,g in wild.groupby("taxon_name",sort=True):
        env,_=N._background_species_audit(auth,land.dropna(subset=list(N.VARIABLES)),sp,land)
        sn,si,_,x,t=T.cohort(sp,g.sort_values("obs_id",kind="stable"),env,ref_ids)
        assert (len(sn),len(si))=={"Cirsium arvense":(45875,40577),"Cirsium vulgare":(30560,44077)}[sp]
        sn,si=sn.copy(),si.copy()
        for f in (sn,si):
            f["ecocode"],f["biocode"],f["eco_status"]=E.assign(f,eco)
            vals,inside=F.sample_local(path,f)
            for s,v in zip(F.SCALES,vals):f[s]=v
            f['soil_class']=J.soil_class(S.assign(f,grids))
            row=dict(species=sp,range_state=f.range_state.iloc[0],records=len(f),
                     unique_eco=int((f.eco_status=="unique").sum()),inside_raster=int(inside.sum()),
                     valid_point=int(f.habitat_point.ne("UNKNOWN").sum()),valid_3x3=int(f.habitat_3x3.ne("UNKNOWN").sum()),valid_9x9=int(f.habitat_9x9.ne("UNKNOWN").sum()),valid_soil=int(f.soil_class.ne("UNKNOWN").sum()))
            expected={("Cirsium arvense","native"):45211,("Cirsium arvense","introduced"):39968,
                ("Cirsium vulgare","native"):30043,("Cirsium vulgare","introduced"):43567}
            assert row["unique_eco"]==expected[(sp,row["range_state"])]
            out["eco_coverage"].append(row);print(json.dumps(row),flush=True)
        if sp=='Cirsium vulgare':
            for f,prefix in ((sn,'N'),(si,'I')):f['component']=R.assign_components(f,prefix,out)
        total+=len(sn)+len(si)
        I.species(sp,sn,si,x,t,env,g,ref,out,replays,prior)
    assert total==161089 and len(replays)==8 and len(out["replay"])==16
    assert len(out["scores"])==128 and len(out["models"])==992 and len(out["replay310"])==96 and len(out["joint_replay"])==128
    tabs={k:pd.DataFrame(v) for k,v in out.items()};tabs["D1_replay"]=pd.DataFrame(replays)
    for k,d in tabs.items():
        assert len(d)>0,(k,"EMPTY_OUTPUT")
        assert not set(d)&{"obs_id","user_id","latitude","longitude","observed_on"}
        d.to_csv(OUT/(k+".csv"),index=False)
    receipt=dict(status="COMPLETE_CV_JOINT_REPERTOIRE_TEMPORAL_TRANSFER",source=total,rows={k:len(v) for k,v in tabs.items()},
        source_receipt=source,lc100_receipt=lc,soil_receipt=soil_receipt,max_replay=float(tabs["replay"].max_abs_error.max()),
        aggregate_only=True,no_regional_eligibility_filter=True,competition_measured=False,edge_field_validated=False,area_opportunity_tested=False,observer_temporal_holdout=True,heldout_introduced_margins_used_for_fit=False,prior_regional_sha256=REG_SHA,prior_joint_sha256=K.PRIOR_SHA,prior_component_sha256=COMP_SHA)
    (OUT/"receipt.json").write_text(json.dumps(receipt,indent=2,allow_nan=False)+"\n")
    print(json.dumps(receipt,indent=2),flush=True)


if __name__=="__main__":
    if "--self-test" in sys.argv:self_test()
    elif "--prepare" in sys.argv:S.prepare();J.soil_prepared();F.prepare()
    else:main()
