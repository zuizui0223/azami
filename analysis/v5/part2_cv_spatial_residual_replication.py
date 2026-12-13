"""Fixed geographic / observer-disjoint diagnostic of CV compositional residuals."""
import hashlib,json,sys,shutil
from pathlib import Path
from zipfile import ZipFile
import numpy as np
import pandas as pd
from scipy.optimize import minimize
from analysis.v5 import part2_regional_environment_standardization as R
K,J,E,I,B,A,D,T,N,F,S=R.K,R.J,R.E,R.I,R.B,R.A,R.D,R.T,R.N,R.F,R.S
BASE,SHA,KEY,TOL,ECO_SHA,EPS=R.BASE,R.SHA,R.KEY,R.TOL,R.ECO_SHA,R.EPS
OUT=A.ROOT/"part2_cv_spatial_residual_replication"
COMP_SHA=R.COMP_SHA
SCALES=(2,5,10)
CONTEXTS=("biome_bio4","soil_habitat_3x3","soil_habitat_3x3_pc3")
PAIRS=(("early0","late1"),("early1","late0"),("late0","late1"))
BINS=("same_block","other_lt500km","other_500_1000km","other_1000_2000km","other_ge2000km")
CATS=("low","middle","high")
MIN_OBS=10
LIM=np.log(10.)

def tilt(p,b):
    t=p*np.exp([b[0],0.,b[1]])
    return t/t.sum(1,keepdims=True)

def fit(p,q,w):
    w=w/w.sum()
    def loss(b):
        z=np.array([b[0],0.,b[1]])
        return float(w@(np.log((p*np.exp(z)).sum(1))-q@z)),(w@(tilt(p,b)-q))[[0,2]]
    opt=minimize(loss,[0.,0.],jac=True,bounds=[(-LIM,LIM)]*2,method="L-BFGS-B",
                 options={"ftol":1e-13,"gtol":1e-8,"maxiter":500})
    f,g=loss(opt.x)
    assert np.max(np.abs(opt.x-np.clip(opt.x-g,-LIM,LIM)))<2e-7
    assert f<=loss(np.zeros(2))[0]+1e-10
    return opt.x

def grid(f,deg):
    y=np.clip(np.floor((f.latitude.to_numpy(float)+90)/deg).astype(int),0,180//deg-1)
    x=np.floor(((f.longitude.to_numpy(float)+180)%360)/deg).astype(int)
    return y*(360//deg)+x

def centroids(ids,deg):
    ids=np.asarray(ids,int);nx=360//deg
    lat=np.deg2rad(-90+(ids//nx+.5)*deg)
    lon=np.deg2rad(-180+(ids%nx+.5)*deg)
    return np.column_stack([np.cos(lat)*np.cos(lon),np.cos(lat)*np.sin(lon),np.sin(lat)])

def frequency(context,y,w,u,mask,block=None,fold=None):
    # Weights normalized over the selected arm/panel before any context exclusion.
    a=np.asarray(mask,bool)&(w>0)
    ix=np.flatnonzero(a)
    ww=w[ix].astype(float)
    d=pd.DataFrame({"context":context[ix],"w":ww/ww.sum() if len(ww) else ww,
                    "u":u[ix],"y":y[ix]})
    keys=["context"]
    if block is not None:
        d["block"]=block[ix];d["fold"]=fold[ix];keys=["fold","context","block"]
    for k in range(3):d[f"j{k}"]=d.w*d.y.eq(k)
    g=d.groupby(keys,sort=True)
    v=g[["w","j0","j1","j2"]].sum().rename(columns={"w":"mass"})
    v["observers"]=g.u.nunique()
    for k in range(3):v[f"p{k}"]=v[f"j{k}"]/v.mass
    assert abs(v.mass.sum()-(1. if len(ix) else 0.))<TOL
    if len(v):np.testing.assert_allclose(v[[f"p{k}" for k in range(3)]].sum(1),1.,atol=TOL)
    return v.reset_index()

def supported(t):
    return t[(t.observers>=MIN_OBS)&~t.context.str.contains("UNKNOWN")].copy()

def fit_fold(meta,coarse,context,labels,weights,users,train,fold,out):
    base=[]
    for i in range(2):
        base.append(supported(frequency(coarse[i],labels[i],weights[i],users[i],train[i])))
    q=base[0].merge(base[1],on="context",suffixes=("_n","_i"),validate="one_to_one")
    row=dict(**meta,fold=fold,status="insufficient_coarse_support",
             native_training_records=int(train[0].sum()),introduced_training_records=int(train[1].sum()),
             coarse_cells=len(q),coarse_shared_mass=float(np.minimum(q.mass_n,q.mass_i).sum()))
    if len(q)<3 or row["coarse_shared_mass"]<=EPS:
        out["training"].append(row)
        return pd.DataFrame(columns=["fold","context","ref0","ref1","ref2","pred0","pred1","pred2"])
    b=fit(q[[f"p{k}_n" for k in range(3)]].to_numpy(),
          q[[f"p{k}_i" for k in range(3)]].to_numpy(),np.minimum(q.mass_n,q.mass_i).to_numpy())
    v=supported(frequency(context[0],labels[0],weights[0],users[0],train[0]))
    parents=v.context.str.rsplit(":",n=1).str[0] if meta["context"]=="soil_habitat_3x3_pc3" else v.context
    v=v[parents.isin(q.context)].copy()
    row.update(status="descriptive",native_contexts=len(v),native_context_mass=float(v.mass.sum()),
               low_ratio=float(np.exp(b[0])),high_ratio=float(np.exp(b[1])),
               boundary=bool(np.max(abs(b))>=LIM-1e-7))
    out["training"].append(row)
    ref=v[[f"p{k}" for k in range(3)]].to_numpy(float)
    pred=tilt(ref,b)
    result=v[["context"]].copy();result["fold"]=fold
    for k in range(3):result[f"ref{k}"]=ref[:,k];result[f"pred{k}"]=pred[:,k]
    return result

def grouped_mean(v,w,iv):
    m=np.bincount(iv,weights=w)
    return np.column_stack([np.bincount(iv,weights=w*v[:,k])/m for k in range(v.shape[1])])[iv]

def loss(q,p,w):
    return float(w@(1+(p*p).sum(1)-2*(q*p).sum(1))/w.sum())

def spatial_metrics(meta,d,out):
    row=dict(**meta,status="no_matched_support",matched_cells=len(d),matched_blocks=int(d.block.nunique()))
    dr=[dict(**meta,distance_bin=v,pairs=0,pair_weight=0.,status="no_support") for v in BINS]
    if not len(d):
        out["scores"].append(row);out["distance"].extend(dr);return
    w=np.minimum(d.mass_a,d.mass_b).to_numpy(float)
    alpha=w.sum();assert alpha>0
    a=d[[f"p{k}_a" for k in range(3)]].to_numpy(float)
    b=d[[f"p{k}_b" for k in range(3)]].to_numpy(float)
    p=d[[f"pred{k}" for k in range(3)]].to_numpy(float)
    ref=d[[f"ref{k}" for k in range(3)]].to_numpy(float)
    row.update(status="matched_only",shared_mass=float(alpha),panel_a_retained=float(d.mass_a.sum()),
               panel_b_retained=float(d.mass_b.sum()),base_brier=loss(b,ref,w),tilt_brier=loss(b,p,w))
    for k,v in enumerate(CATS):
        row[v+"_a_gap"]=float(w@(a[:,k]-p[:,k])/alpha)
        row[v+"_b_gap"]=float(w@(b[:,k]-p[:,k])/alpha)
    # Exact common context / fitted-model stratum, with >1 distinct geographic block.
    group=d.groupby(["fold","context"],sort=True).ngroup().to_numpy()
    keep=np.bincount(group)[group]>=2
    row["repeated_cells"]=int(keep.sum());row["repeated_mass"]=float(w[keep].sum())
    if not keep.any():
        out["scores"].append(row);out["distance"].extend(dr);return
    x=d.iloc[np.flatnonzero(keep)].reset_index(drop=True)
    w=w[keep];a=a[keep];b=b[keep];p=p[keep]
    iv=x.groupby(["fold","context"],sort=True).ngroup().to_numpy()
    z=w.sum();row.update(status="descriptive",repeated_blocks=int(x.block.nunique()),
                          repeated_context_fold_groups=len(np.unique(iv)))
    ar=a-p;br=b-p
    ac=ar-grouped_mean(ar,w,iv);bc=br-grouped_mean(br,w,iv)
    # Baseline cancels exactly since a single prediction is used per context/fold.
    np.testing.assert_allclose(ac,a-grouped_mean(a,w,iv),atol=TOL,rtol=0)
    np.testing.assert_allclose(bc,b-grouped_mean(b,w,iv),atol=TOL,rtol=0)
    cov=w@(ac*bc)/z;va=w@(ac*ac)/z;vb=w@(bc*bc)/z
    for k,v in enumerate(CATS):
        row[v+"_centered_covariance"]=float(cov[k])
        row[v+"_centered_variance_a"]=float(va[k]);row[v+"_centered_variance_b"]=float(vb[k])
        row[v+"_centered_correlation"]=float(cov[k]/np.sqrt(va[k]*vb[k])) if va[k]*vb[k]>EPS**2 else np.nan
        row[v+"_centered_same_sign_weight"]=float(w@((ac[:,k]*bc[:,k])>0)/z)
    # Same-place local correction vs same-context correction, equal .5 blend.
    cmean=grouped_mean(a,w,iv)
    pc=.5*p+.5*cmean;pl=.5*p+.5*a
    row.update(repeated_tilt_brier=loss(b,p,w),context_correction_brier=loss(b,pc,w),
               local_correction_brier=loss(b,pl,w))
    row["local_over_context_brier_gain"]=row["context_correction_brier"]-row["local_correction_brier"]
    for k,v in enumerate(CATS):
        row[v+"_local_over_context_brier_gain"]=float(w@((b[:,k]-pc[:,k])**2-(b[:,k]-pl[:,k])**2)/z)
    np.testing.assert_allclose(sum(row[v+"_local_over_context_brier_gain"] for v in CATS),row["local_over_context_brier_gain"],atol=TOL)
    # Directed pair weights w_i*w_j/context mass. Same block is a separate bin.
    counts=np.zeros(5,dtype=np.int64);mass=np.zeros(5);num=np.zeros((5,3))
    for k in np.unique(iv):
        m=np.flatnonzero(iv==k);ww=w[m];coords=centroids(x.block.to_numpy()[m],int(meta["degree"]))
        dist=R.EARTH*np.arccos(np.clip(coords@coords.T,-1,1))
        ids=np.digitize(dist,[500.,1000.,2000.])+1;np.fill_diagonal(ids,0)
        pairw=np.outer(ww,ww)/ww.sum()
        for j in range(5):
            hit=ids==j;counts[j]+=int(hit.sum());mass[j]+=float(pairw[hit].sum())
            for t in range(3):num[j,t]+=float((pairw*np.outer(ac[m,t],bc[m,t]))[hit].sum())
    np.testing.assert_allclose(mass.sum(),z,atol=TOL)
    np.testing.assert_allclose(num.sum(0),0,atol=TOL)
    for j,r in enumerate(dr):
        r.update(pairs=int(counts[j]),pair_weight=float(mass[j]))
        if mass[j]>EPS:
            r["status"]="descriptive"
            for t,v in enumerate(CATS):r[v+"_centered_cross_product"]=float(num[j,t]/mass[j])
    out["scores"].append(row);out["distance"].extend(dr)

def standardize(meta,arms,frames,users,bio,out):
    weights=[a["w"] for a in arms];u=[np.asarray(v,str) for v in users]
    comp=[f.component.to_numpy(str) for f in frames]
    year=[pd.to_datetime(f.observed_on,format="mixed",errors="coerce",utc=True).dt.year.to_numpy(float) for f in frames]
    early=[(y>=2018)&(y<=2021) for y in year];late=[(y>=2022)&(y<=2025) for y in year]
    bucket=[K.hashes(v,"cv_spatial_observer_v1")%4 for v in u]
    base=[R.combine(f.biocode.to_numpy(str),b) for f,b in zip(frames,bio)]
    h=[R.combine(a,f.soil_class.to_numpy(str),f.habitat_3x3.to_numpy(str)) for a,f in zip(base,frames)]
    fine=[R.combine(a,b) for a,b in zip(h,R.pc_bins(arms))]
    selected=[(comp[0]=="N001")&(weights[0]>0),(comp[1]=="I001")&(weights[1]>0)]
    for degree in SCALES:
        block=[grid(f,degree) for f in frames]
        folds=[K.hashes(v.astype(str),f"cv_spatial_block_{degree}_v1")%4 for v in block]
        for context,c in zip(CONTEXTS,(base,h,fine)):
            coarse=base if context=="biome_bio4" else h
            for j,t in enumerate(B.TRAITS):
                key=dict(**meta,degree=degree,context=context,outcome=t)
                y=[a["labels"][:,j] for a in arms];preds=[]
                for fold in range(4):
                    train=[s&e&(b>=2)&(g!=fold) for s,e,b,g in zip(selected,early,bucket,folds)]
                    assert not set(u[0][train[0]])&set(u[1][selected[1]&(bucket[1]<2)])
                    assert not set(u[1][train[1]])&set(u[1][selected[1]&(bucket[1]<2)])
                    preds.append(fit_fold(key,coarse,c,y,weights,u,train,fold,out))
                pred=pd.concat(preds,ignore_index=True)
                evals={}
                for name,mask in (("early0",early[1]&(bucket[1]==0)),("early1",early[1]&(bucket[1]==1)),
                                  ("late0",late[1]&(bucket[1]==0)),("late1",late[1]&(bucket[1]==1))):
                    evals[name]=supported(frequency(c[1],y[1],weights[1],u[1],selected[1]&mask,block[1],folds[1]))
                for aa,bb in PAIRS:
                    d=evals[aa].merge(evals[bb],on=["fold","context","block"],suffixes=("_a","_b"),validate="one_to_one")
                    if len(pred):d=d.merge(pred,on=["fold","context"],validate="many_to_one")
                    else:d=d.iloc[:0]
                    spatial_metrics(dict(**key,panel_a=aa,panel_b=bb),d,out)

def self_test():
    R.self_test()
    rng=np.random.default_rng(89023)
    for _ in range(100):
        p=rng.dirichlet([2,3,2],size=24);b=rng.uniform(-1,1,2);q=tilt(p,b)
        np.testing.assert_allclose(fit(p,q,rng.uniform(.1,1,24)),b,atol=2e-6,rtol=0)
    # Two contexts, known same-place stable residual, completely independent panels by construction.
    d=pd.DataFrame(dict(fold=[0]*6,context=["c"]*3+["d"]*3,block=[20,21,22,23,24,25],
                        mass_a=[1/6]*6,mass_b=[1/6]*6))
    q=np.array([[.15,.35,.50],[.25,.5,.25],[.4,.45,.15]]*2)
    p=np.tile([.25,.45,.30],(6,1))
    for k in range(3):
        d[f"p{k}_a"]=q[:,k];d[f"p{k}_b"]=q[:,k]
        d[f"pred{k}"]=p[:,k];d[f"ref{k}"]=p[:,k]
    out={"scores":[],"distance":[]}
    spatial_metrics({"degree":5},d,out)
    assert out["scores"][0]["high_centered_correlation"]>1-1e-10
    assert out["scores"][0]["local_over_context_brier_gain"]>0
    d[[f"p{k}_b" for k in range(3)]]=np.tile([.25,.45,.30],(6,1))
    spatial_metrics({"degree":5},d,out)
    assert abs(out["scores"][1]["high_centered_covariance"])<TOL
    assert out["scores"][1]["local_over_context_brier_gain"]<0
    spatial_metrics({"degree":5},d.iloc[:0],out)
    assert out["scores"][2]["status"]=="no_matched_support"
    print("PASS 100 tilt recovery tests, known spatial repeatability, no-structure negative control, empty support",flush=True)

def main():
    self_test();K.load_prior();R.load_component_reference()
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
    total=0;out={k:[] for k in ("component_replay","scores","training","distance","replay","joint_replay","eco_coverage")};replays=[]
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
    assert len(out["scores"])==648 and len(out["training"])==864 and len(out["distance"])==3240 and len(out["joint_replay"])==128
    tabs={k:pd.DataFrame(v) for k,v in out.items()};tabs["D1_replay"]=pd.DataFrame(replays)
    for k,d in tabs.items():
        assert len(d)>0,(k,"EMPTY_OUTPUT")
        assert not set(d)&{"obs_id","user_id","latitude","longitude","observed_on"}
        d.to_csv(OUT/(k+".csv"),index=False)
    receipt=dict(status="COMPLETE_CV_SPATIAL_RESIDUAL_REPLICATION",source=total,rows={k:len(v) for k,v in tabs.items()},
        source_receipt=source,lc100_receipt=lc,soil_receipt=soil_receipt,max_replay=float(tabs["replay"].max_abs_error.max()),
        aggregate_only=True,no_regional_eligibility_filter=True,competition_measured=False,edge_field_validated=False,area_opportunity_tested=False,geographic_observer_disjoint_baseline=True,geographic_cells_exported=False,prior_joint_sha256=K.PRIOR_SHA,prior_component_sha256=COMP_SHA)
    (OUT/"receipt.json").write_text(json.dumps(receipt,indent=2,allow_nan=False)+"\n")
    print(json.dumps(receipt,indent=2),flush=True)


if __name__=="__main__":
    if "--self-test" in sys.argv:self_test()
    elif "--prepare" in sys.argv:S.prepare();J.soil_prepared();F.prepare()
    else:main()
