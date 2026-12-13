"""Native geographic holdout and equal-depth transfer diagnostic (fixed strata)."""
import hashlib,json,sys,shutil
from pathlib import Path
from zipfile import ZipFile
import numpy as np
import pandas as pd
from analysis.v5 import part2_joint_soil_habitat as J
E,I,B,A,D,T,N,F,S=J.E,J.I,J.B,J.A,J.D,J.T,J.N,J.F,J.S
BASE,SHA,KEY,TOL,ECO_SHA,EPS=J.BASE,J.SHA,J.KEY,J.TOL,J.ECO_SHA,J.EPS
OUT=A.ROOT/"part2_soil_habitat_native_calibration"
PRIOR_SHA="087e036027d55616952b1a016bfb0137373239756fbdd8676e07f493d38e136a"
PRIOR=None
MODELS=("M0","MS","MH","MSH","MSH20")
DEPTH=10

def load_prior():
    global PRIOR
    p=A.ROOT/"private/pr307_reference.zip"
    assert hashlib.sha256(p.read_bytes()).hexdigest()==PRIOR_SHA
    with ZipFile(p) as z:
        assert z.testzip() is None
        rec=json.load(z.open("receipt.json"))
        assert rec["source"]==161089 and rec["rows"]["scores"]==512
        PRIOR=pd.read_csv(z.open("scores.csv"),dtype={"region":str,"continent":str},float_precision="round_trip")
    PRIOR=PRIOR.query('scale=="habitat_3x3" and panel=="all_years"').set_index(KEY+["adjustment","outcome","parent"])
    assert len(PRIOR)==128 and PRIOR.index.is_unique

def hashes(values,salt):
    # Fixed deterministic unsigned 64-bit hash; no Python process-randomized hash().
    a=np.asarray(values,dtype=str)
    v,inv=np.unique(a,return_inverse=True)
    h=np.array([int.from_bytes(hashlib.sha256((salt+"|"+x).encode()).digest()[:8],"big") for x in v],dtype=np.uint64)
    return h[inv]

def blocks(f):
    y=f.latitude.to_numpy(float);x=f.longitude.to_numpy(float)
    assert np.isfinite(x).all() and np.isfinite(y).all()
    a=np.clip(np.floor((y+90)/20).astype(int),0,8)
    b=np.floor(((x+180)%360)/20).astype(int)
    return np.array([f"{i}:{j}" for i,j in zip(a,b)])

def split_masks(frames,users,weights,fold):
    b=[blocks(f) for f in frames]
    uf=[hashes(u,"observer_fold_v1")%4 for u in users]
    bf=[hashes(v,"block_fold_v1")%4 for v in b]
    tr=(bf[0]!=fold)&(uf[0]!=fold)&(uf[0]!=(fold+1)%4)&(weights[0]>0)
    na=(bf[0]==fold)&(uf[0]==fold)&(weights[0]>0)
    it=(uf[1]==(fold+1)%4)&~np.isin(b[1],np.unique(b[0][tr]))&(weights[1]>0)
    masks=(tr,na,it)
    U=[set(users[j][m]) for j,m in zip((0,0,1),masks)]
    assert not(U[0]&U[1] or U[0]&U[2] or U[1]&U[2])
    assert not set(b[0][tr])&set(b[0][na]) and not set(b[0][tr])&set(b[1][it])
    return masks,b

def arms_cells(f,y,w,u,obs,levels):
    ix=np.searchsorted(levels,f)
    p=np.bincount(ix,weights=w,minlength=len(levels))
    j=np.column_stack([np.bincount(ix,weights=w*(y==k),minlength=len(levels)) for k in range(3)])
    np.testing.assert_allclose(j.sum(1),p,atol=TOL)
    df=pd.DataFrame(dict(i=ix,u=u,w=w,obs=obs,y=y))
    ow=df.groupby(["i","u"],sort=False).w.sum()
    n=ow.groupby(level=0).size().reindex(range(len(levels)),fill_value=0).to_numpy()
    sq=ow.pow(2).groupby(level=0).sum().reindex(range(len(levels)),fill_value=0).to_numpy()
    ess=np.divide(p*p,sq,out=np.zeros_like(p),where=sq>0)
    return p,j,n,ess,df

def model_probs(levels,p,a,ess):
    parts=[s.split("|") for s in levels]
    keys=[np.array([x[0] for x in parts]),np.array([x[0]+"|"+x[1] for x in parts]),
          np.array([x[0]+"|"+x[2] for x in parts]),levels]
    out=[]
    for k in keys:
        pred=np.zeros_like(a)
        for v in np.unique(k):
            q=k==v;pred[q]=a[q].sum(0)/p[q].sum()
        out.append(pred)
    r=ess/(ess+20.)
    out.append(r[:,None]*out[-1]+(1-r[:,None])*out[0])
    for v in out:np.testing.assert_allclose(v.sum(1),1.,atol=TOL)
    return out

def scores(actual,pred,w):
    diff=w@(actual-pred)
    marginal=float(.5*np.abs(diff).sum())
    conditional=float(w@(.5*np.abs(actual-pred).sum(1)))
    brier=float(w@(1+(pred*pred).sum(1)-2*(actual*pred).sum(1)))
    assert marginal<=conditional+TOL and -TOL<=brier<=2+TOL
    return marginal,conditional,brier,diff

def matched_depth(df,keep,draw):
    # Exactly ten observers per cell, one observation each. Outcome never used for ranking.
    d=df[df.i.isin(keep)].copy()
    d["urank"]=hashes(d.u.to_numpy(),f"depth_observer_v1_{draw}")
    d["orank"]=hashes(d.obs.to_numpy(),f"depth_record_v1_{draw}")
    d=d.sort_values(["i","urank","u","orank","obs"],kind="stable").drop_duplicates(["i","u"])
    d=d.groupby("i",sort=False).head(DEPTH)
    counts=d.groupby("i").size().reindex(keep)
    assert counts.eq(DEPTH).all()
    j=np.searchsorted(keep,d.i.to_numpy())
    a=np.column_stack([np.bincount(j,weights=d.y.eq(k).to_numpy(float),minlength=len(keep)) for k in range(3)])/DEPTH
    np.testing.assert_allclose(a.sum(1),1.,atol=TOL)
    return a

def add_scores(row,actuals,preds,w):
    for name,pr in zip(MODELS,preds):
        for arm,a in zip(("native","introduced"),actuals):
            marg,cond,bs,diff=scores(a,pr,w)
            pre=arm+"_"+name
            row.update({pre+"_marginal_TV":marg,pre+"_conditional_TV":cond,pre+"_Brier":bs})
            for i,v in enumerate(diff):row[pre+f"_residual_{i}"]=float(v)
        for metric in ("marginal_TV","conditional_TV","Brier"):
            row[name+"_introduced_minus_native_"+metric]=row["introduced_"+name+"_"+metric]-row["native_"+name+"_"+metric]
            for arm in ("native","introduced"):
                row[arm+"_"+name+"_gain_"+metric]=row[arm+"_M0_"+metric]-row[arm+"_"+name+"_"+metric]
    return row

def compare(meta,fine,labels,weights,users,obs,out):
    row=dict(**meta,status="empty_arm")
    if min(map(len,fine))==0:
        out["scores"].append(row)
        out["depth"].extend(dict(**row,draw=k) for k in range(4))
        return
    levels=np.unique(np.concatenate(fine))
    data=[arms_cells(f,y,w,u,o,levels) for f,y,w,u,o in zip(fine,labels,weights,users,obs)]
    p,j,n,ess,df=zip(*data)
    ok=np.logical_and.reduce([a>=DEPTH for a in n])&np.array(["UNKNOWN" not in v for v in levels])
    shared=np.minimum(np.minimum(p[0],p[1]),p[2])*ok
    mass=float(shared.sum())
    row.update(status="no_common_support",shared_mass=mass,train_retained=float(p[0][ok].sum()),
               native_retained=float(p[1][ok].sum()),introduced_retained=float(p[2][ok].sum()),
               eligible_cells=int(ok.sum()),total_cells=len(levels))
    for k in np.flatnonzero(ok):
        cr=dict(**meta,cell=levels[k],shared_mass=float(shared[k]))
        for arm,q,a,nn,e in zip(("train","native","introduced"),p,j,n,ess):
            cr.update({arm+"_mass":float(q[k]),arm+"_observers":int(nn[k]),arm+"_observer_ESS":float(e[k])})
            cr.update({arm+f"_joint_{i}":float(a[k,i]) for i in range(3)})
        out["cells"].append(cr)
    if mass<=EPS:
        out["scores"].append(row);out["depth"].extend(dict(**row,draw=k) for k in range(4));return
    w=shared[ok]/mass
    preds=model_probs(levels[ok],p[0][ok],j[0][ok],ess[0][ok])
    actuals=[a[ok]/q[ok,None] for a,q in zip(j[1:],p[1:])]
    row["status"]="descriptive"
    out["scores"].append(add_scores(row,actuals,preds,w))
    keep=np.flatnonzero(ok)
    for draw in range(4):
        actuals=[matched_depth(d,keep,draw) for d in df[1:]]
        out["depth"].append(add_scores(dict(**meta,draw=draw,status="descriptive",shared_mass=mass),actuals,preds,w))

def calibrate(meta,arms,frames,users,bio,out):
    weights=[a["w"] for a in arms]
    users=[np.asarray(u,str) for u in users]
    obs=[f.obs_id.astype(str).to_numpy() for f in frames]
    biome=[f.biocode.to_numpy(str) for f in frames]
    h=[f.habitat_3x3.to_numpy(str) for f in frames];s=[f.soil_class.to_numpy(str) for f in frames]
    for fold in range(4):
        masks,block=split_masks(frames,users,weights,fold)
        ids=(0,0,1)
        k=dict(**meta,fold=fold)
        subweights=[];uu=[];oo=[]
        for arm,i,m in zip(("train","native","introduced"),ids,masks):
            v=weights[i][m];mass=float(v.sum())
            subweights.append(v/mass if mass>0 else v)
            uu.append(users[i][m]);oo.append(obs[i][m])
            outrow=dict(**k,arm=arm,records=int(m.sum()),observers=int(len(set(users[i][m]))),
                        blocks=int(len(set(block[i][m]))),original_arm_mass=mass)
            # Split table one row per fold, with separate arm-specific fields.
            if arm=="train":split=dict(k)
            split.update({arm+"_"+kk:outrow[kk] for kk in ("records","observers","blocks","original_arm_mass")})
        out["split"].append(split)
        outcomes=[("BIO4","biome",biome,bio)]
        for j,t in enumerate(B.TRAITS):
            par=[F.combine(v,np.asarray(z,str)) for v,z in zip(biome,bio)]
            outcomes.append((t,"biome_BIO4",par,[a["labels"][:,j] for a in arms]))
        for t,par,pa,y in outcomes:
            fine=[np.array([f"{a}|{b}|{c}" for a,b,c in zip(pa[i][m],s[i][m],h[i][m])]) for i,m in zip(ids,masks)]
            lab=[y[i][m] for i,m in zip(ids,masks)]
            compare(dict(**k,outcome=t,parent=par),fine,lab,subweights,uu,oo,out)

def replay_and_calibrate(key,arms,frames,users,bio,out):
    temp={k:[] for k in ("cell","scores","coverage")}
    J.compute(key,arms,frames,users,bio,"habitat_3x3","all_years",temp)
    assert len(temp["scores"])==8
    for row in temp["scores"]:
        old=PRIOR.loc[tuple(row[k] for k in KEY+["adjustment","outcome","parent"])]
        err=0.;n=0
        assert row["status"]==old.status
        for k,v in row.items():
            if k not in old.index or k in ("panel","status"):continue
            if isinstance(v,(int,float,np.number)):
                x=float(old[k]);assert np.isfinite(x)==np.isfinite(v)
                if np.isfinite(x):err=max(err,abs(float(v)-x));n+=1
        assert err<TOL and n>90,(err,n)
        out["joint_replay"].append(dict(**key,outcome=row["outcome"],parent=row["parent"],numeric_checks=n,max_error=err))
    calibrate(key,arms,frames,users,bio,out)

def self_test():
    J.self_test()
    n=60;f=np.repeat(["B4|P0C0|HERBACEOUS","B4|P1C1|FOREST_EDGE"],30)
    y=np.repeat([0,2],30);w=np.full(n,1/n)
    uu=[np.array([f"{j}-{i}" for i in range(n)]) for j in range(3)]
    out={k:[] for k in ("cells","scores","depth")}
    compare({},[f]*3,[y]*3,[w]*3,uu,uu,out)
    r=out["scores"][0]
    np.testing.assert_allclose([r["shared_mass"],r["native_MSH_conditional_TV"],r["introduced_MSH_conditional_TV"]],[1,0,0],atol=TOL)
    assert r["native_M0_conditional_TV"]>0 and len(out["depth"])==4
    assert all(abs(v["native_MSH_conditional_TV"])<TOL for v in out["depth"])
    out={k:[] for k in ("cells","scores","depth")}
    compare({},[f]*3,[y,y,2-y],[w]*3,uu,uu,out)
    np.testing.assert_allclose(out["scores"][0]["MSH_introduced_minus_native_conditional_TV"],1,atol=TOL)
    fr=[pd.DataFrame(dict(latitude=np.linspace(-70,70,n),longitude=np.linspace(-170,170,n)))]*2
    for fold in range(4):split_masks(fr,[uu[0],uu[1]],[w,w],fold)
    print("PASS native transfer, known shift, matched observer depth and split isolation",flush=True)

def analyze(L0,L1,x0,x1,y0,y1,u0,u1,r10,r11,r30,r31,B0,B1,cut,meta,out,frame0,frame1,prior):
    _,_,f0,f1=D.analog(B0,B1)
    for adj,fs in (("raw",(np.ones(L0.shape),np.ones(L1.shape))),("common_availability",(f0,f1))):
        arms=[B.full_arm(L,f,x,y,cut,rr,reg) for L,f,x,y,rr,reg in zip((L0,L1),fs,(x0,x1),(y0,y1),(r10,r11),(r30,r31))]
        key=dict(**meta,adjustment=adj);oldkey=tuple(key[k] for k in KEY+["adjustment"])
        threshold=B.P.quantile(arms[0]["x"],arms[0]["w"])
        np.testing.assert_allclose(threshold,prior["thresholds"].loc[oldkey,["q05","q50","q95"]].to_numpy(float),atol=TOL)
        bio=[B.climate_labels(a["x"],threshold) for a in arms];err=0.
        for arm,a,lab in zip(("reference","target"),arms,bio):
            for j,t in enumerate(B.TRAITS):
                for k,l in enumerate(B.LEVELS):
                    for c,climate in enumerate(B.CLIMATES):
                        joint=float(a["w"][(lab==c)&(a["labels"][:,j]==k)].sum())
                        old=prior["strata"].loc[oldkey+(t,l,climate),arm+"_joint_mass"]
                        err=max(err,abs(joint-float(old)))
        assert err<TOL
        out["replay"].append(dict(**key,max_abs_error=err))
        replay_and_calibrate(key,arms,(frame0,frame1),(u0,u1),bio,out)




def main():
    self_test();load_prior()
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
    I.infer=analyze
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
    total=0;out={k:[] for k in ("split","cells","scores","depth","replay","joint_replay","eco_coverage")};replays=[]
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
        total+=len(sn)+len(si)
        I.species(sp,sn,si,x,t,env,g,ref,out,replays,prior)
    assert total==161089 and len(replays)==8 and len(out["replay"])==16
    assert len(out["scores"])==256 and len(out["joint_replay"])==128 and len(out["split"])==64 and len(out["depth"])==1024
    tabs={k:pd.DataFrame(v) for k,v in out.items()};tabs["D1_replay"]=pd.DataFrame(replays)
    for k,d in tabs.items():
        assert len(d)>0,(k,"EMPTY_OUTPUT")
        assert not set(d)&{"obs_id","user_id","latitude","longitude","observed_on"}
        d.to_csv(OUT/(k+".csv"),index=False)
    receipt=dict(status="COMPLETE_SOIL_HABITAT_NATIVE_CALIBRATION",source=total,rows={k:len(v) for k,v in tabs.items()},
        source_receipt=source,lc100_receipt=lc,soil_receipt=soil_receipt,max_replay=float(tabs["replay"].max_abs_error.max()),
        aggregate_only=True,no_regional_eligibility_filter=True,competition_measured=False,edge_field_validated=False,area_opportunity_tested=False,folds=4,matched_observer_depth=10,prior_joint_sha256=PRIOR_SHA)
    (OUT/"receipt.json").write_text(json.dumps(receipt,indent=2,allow_nan=False)+"\n")
    print(json.dumps(receipt,indent=2),flush=True)
if __name__=="__main__":
    if "--self-test" in sys.argv:self_test()
    elif "--prepare" in sys.argv:
        S.prepare();J.soil_prepared();F.prepare()
    else:main()
