"""Same-support factorial soil and vegetation composition reconstruction."""
import hashlib,json,sys,shutil
from pathlib import Path
from zipfile import ZipFile
import numpy as np
import pandas as pd
from analysis.v5 import part2_forest_edge_context as F
from analysis.v5 import part2_soil_climate_opportunity as S
E,I,B,A,D,T,N=F.E,F.I,F.B,F.A,F.D,F.T,F.N
BASE,SHA,KEY,TOL,ECO_SHA,EPS=F.BASE,F.SHA,F.KEY,F.TOL,F.ECO_SHA,F.EPS
OUT=A.ROOT/"part2_joint_soil_habitat"
SCALES=("habitat_3x3","habitat_9x9")
MODELS=("M0","MS","MH","MSH")
SOIL_HASHES={"ph":"70a3adadd57c01827d1daf177790ad0880bfd6f9de64d33279641b9a32eb1c58",
             "clay":"21f5b3eb47bfdf4048f320956763e1fb02a4a0e85304361edf618940619c5c41"}
GRID_SHA="f28a3165a0d04fe4a320dd94a6eafb0edffdbd9e4e191b57c33bc0d7193481b0"

def soil_prepared():
    rec=json.loads((S.TEMP/"source_receipt.json").read_text())
    for k,sha in SOIL_HASHES.items():
        assert rec["layers"][k]["sha256"]==rec["layers"][k]["official_sha256"]==sha
    f=S.TEMP/"soil_grid.npz"
    assert hashlib.sha256(f.read_bytes()).hexdigest()==rec["grid_sha256"]
    # NPZ container bytes can vary with library version; retain exact prior digest
    # as a gate for this frozen run, rather than silently substituting a grid.
    assert rec["grid_sha256"]==GRID_SHA
    with np.load(f) as z:g=(z["ph"],z["clay"])
    assert g[0].shape==g[1].shape==(360,720)
    assert np.isfinite(g[0]+g[1]).sum()==67656
    return g,rec

def soil_class(v):
    v=np.asarray(v,float);assert v.ndim==2 and v.shape[1]==2
    ok=np.isfinite(v).all(1)&(v[:,0]>=0)&(v[:,0]<=14)&(v[:,1]>=0)&(v[:,1]<=100)
    a=np.searchsorted([5.5,7.0],v[:,0],side="right")
    b=np.searchsorted([20.,40.],v[:,1],side="right")
    lab=np.array([f"P{i}C{j}" for i,j in zip(a,b)])
    return np.where(ok,lab,"UNKNOWN")

def tv(a,b):
    return float(.5*np.abs(a-b).sum())

def bounds(known,actual,missing):
    # Min reached by filling deficits; max at a vertex of missing-mass simplex.
    assert abs(known.sum()+missing-1)<TOL and abs(actual.sum()-1)<TOL
    lo=float(np.maximum(known-actual,0.).sum())
    hi=max(tv(known+missing*v,actual) for v in np.eye(len(actual)))
    assert -TOL<=lo<=hi+TOL<=1+2*TOL
    return lo,hi

def gains(row,key,values):
    a,s,h,z=values
    gs=a-s;gh=a-h;g=a-z
    row.update({key+"_soil_single":gs,key+"_habitat_single":gh,key+"_joint_gain":g,
                key+"_soil_after_habitat":h-z,key+"_habitat_after_soil":s-z,
                key+"_soil_shapley":.5*(gs+h-z),key+"_habitat_shapley":.5*(gh+s-z),
                key+"_redundancy":gs+gh-g})
    assert abs(row[key+"_soil_shapley"]+row[key+"_habitat_shapley"]-g)<TOL

def summarize(k,parents,soils,habs,labels,weights,users,out):
    fine=[np.array([f"{p}|{s}|{h}" for p,s,h in zip(pp,ss,hh)]) for pp,ss,hh in zip(parents,soils,habs)]
    levels=np.unique(np.r_[fine[0],fine[1]])
    mass=[];joint=[];nusers=[]
    for f,y,w,u in zip(fine,labels,weights,users):
        ix=np.searchsorted(levels,f)
        mass.append(np.bincount(ix,weights=w,minlength=len(levels)))
        joint.append(np.column_stack([np.bincount(ix,weights=w*(y==c),minlength=len(levels)) for c in range(3)]))
        nusers.append(pd.DataFrame(dict(g=f[w>0],u=u[w>0])).drop_duplicates().groupby("g").size().reindex(levels,fill_value=0).to_numpy())
    p,q=mass;a,b=joint
    np.testing.assert_allclose(a.sum(1),p,atol=TOL);np.testing.assert_allclose(b.sum(1),q,atol=TOL)
    np.testing.assert_allclose([p.sum(),q.sum()],[1,1],atol=TOL)
    ok=(nusers[0]>=10)&(nusers[1]>=10)&np.array(["UNKNOWN" not in v for v in levels])
    sh=np.where(ok,np.minimum(p,q),0.);alpha=float(sh.sum());ret=float(q[ok].sum());missing=max(0.,1-ret)
    row=dict(**k,status="descriptive" if alpha>EPS else "no_common_support",shared_mass=alpha,
             target_retained=ret,native_retained=float(p[ok].sum()),eligible_cells=int(ok.sum()),total_cells=len(levels))
    for j,v in enumerate(levels):
        out["cell"].append(dict(**k,cell=v,supported=bool(ok[j]),native_mass=p[j],target_mass=q[j],
          native_observers=int(nusers[0][j]),target_observers=int(nusers[1][j]),shared_mass=sh[j],
          **{f"native_joint_{i}":a[j,i] for i in range(3)},**{f"target_joint_{i}":b[j,i] for i in range(3)}))
    if alpha<=EPS:
        out["scores"].append(row);return
    p,q,a,b,sh=p[ok],q[ok],a[ok],b[ok],sh[ok]
    parts=[v.split("|") for v in levels[ok]]
    keys=[np.array([t[0] for t in parts]),np.array([t[0]+"|"+t[1] for t in parts]),
          np.array([t[0]+"|"+t[2] for t in parts]),levels[ok]]
    actual=b/q[:,None];actual_all=joint[1].sum(0)
    fitted=[]
    for key in keys:
        pred=np.zeros_like(a)
        for g in np.unique(key):
            j=key==g
            pred[j]=a[j].sum(0)/p[j].sum()
        np.testing.assert_allclose(pred.sum(1),1,atol=TOL)
        fitted.append(pred)
    np.testing.assert_allclose(fitted[-1],a/p[:,None],atol=TOL)
    for weight,w in (("shared",sh/alpha),("target",q/ret)):
        target=w@actual
        marg=[];cond=[]
        for name,pred in zip(MODELS,fitted):
            pp=w@pred
            v=tv(target,pp);t=float(w@(.5*np.abs(actual-pred).sum(1)))
            assert v<=t+TOL
            marg.append(v);cond.append(t)
            for j in range(3):row[f"{weight}_{name}_residual_{j}"]=float(target[j]-pp[j])
            row[f"{weight}_{name}_marginal_TV"]=v
            row[f"{weight}_{name}_conditional_TV"]=t
            if weight=="target":
                lo,hi=bounds(q@pred,actual_all,missing)
                row[f"{name}_full_marginal_lo"]=lo;row[f"{name}_full_marginal_hi"]=hi
                row[f"{name}_full_conditional_lo"]=ret*t
                row[f"{name}_full_conditional_hi"]=min(1.,ret*t+missing)
        gains(row,weight+"_marginal",marg);gains(row,weight+"_conditional",cond)
    for a0,a1,lab in (("M0","MS","soil_single"),("M0","MH","habitat_single"),("M0","MSH","joint"),
                       ("MH","MSH","soil_after_habitat"),("MS","MSH","habitat_after_soil")):
        for kind in ("marginal","conditional"):
            pre=f"full_{kind}_{lab}"
            row[pre+"_lo"]=row[f"{a0}_full_{kind}_lo"]-row[f"{a1}_full_{kind}_hi"]
            row[pre+"_hi"]=row[f"{a0}_full_{kind}_hi"]-row[f"{a1}_full_{kind}_lo"]
            assert row[pre+"_lo"]<=row[pre+"_hi"]+TOL
    out["scores"].append(row)

def compute(meta,arms,frames,users,bio,scale,panel,out):
    years=[pd.to_datetime(f.observed_on,format="mixed",errors="coerce",utc=True).dt.year.to_numpy(float) for f in frames]
    mask=[np.ones(len(y),bool) if panel=="all_years" else y==2019 for y in years]
    mass=[float(a["w"][m].sum()) for a,m in zip(arms,mask)]
    k=dict(meta,panel=panel,scale=scale)
    if min(mass)<=EPS:
        out["coverage"].append(dict(**k,arm="both",status="empty_arm"))
        return
    w=[a["w"]*m/s for a,m,s in zip(arms,mask,mass)]
    h=[f[scale].to_numpy(str) for f in frames];s=[f.soil_class.to_numpy(str) for f in frames]
    for arm,hh,ss,ww in zip(("reference","target"),h,s,w):
        out["coverage"].append(dict(**k,arm=arm,status="complete",
            habitat_valid_mass=float(ww[hh!="UNKNOWN"].sum()),soil_valid_mass=float(ww[ss!="UNKNOWN"].sum()),
            joint_valid_mass=float(ww[(hh!="UNKNOWN")&(ss!="UNKNOWN")].sum())))
    biome=[f.biocode.to_numpy(str) for f in frames];b=[np.asarray(v,dtype=str) for v in bio]
    for name,pa in (("pooled",[np.full(len(v),"all") for v in h]),("biome",biome)):
        summarize(dict(**k,outcome="BIO4",parent=name),pa,s,h,bio,w,users,out)
    for j,tr in enumerate(B.TRAITS):
        labs=[a["labels"][:,j] for a in arms]
        for name,pa in (("BIO4",b),("biome_BIO4",[F.combine(v,z) for v,z in zip(biome,b)])):
            summarize(dict(**k,outcome=tr,parent=name),pa,s,h,labs,w,users,out)

def self_test():
    F.self_test();S.self_test()
    np.testing.assert_array_equal(soil_class([[5.4,19],[5.5,20],[7,40],[np.nan,20]]),["P0C0","P1C1","P2C2","UNKNOWN"])
    # Known mass .7, deficits .4, excess .1: exact min .1, max .4.
    np.testing.assert_allclose(bounds(np.array([.4,.3,0]),np.array([.3,.3,.4]),.3),[.1,.4],atol=TOL)
    n=400
    soil=np.repeat(["P0C0","P1C1"],200);hab=np.tile(np.repeat(["HERBACEOUS","FOREST_EDGE"],100),2)
    label=(soil=="P1C1").astype(int)
    out={k:[] for k in ("cell","scores","coverage")}
    w=np.r_[np.full(200,.001),np.full(200,.004)]
    summarize({},[np.full(n,"B4")]*2,[soil]*2,[hab]*2,[label]*2,
       [np.full(n,1/n),w],[np.arange(n),np.arange(n)+n],out)
    r=out["scores"][0]
    np.testing.assert_allclose([r["shared_mass"],r["MSH_full_conditional_lo"],r["shared_conditional_MSH"] if "shared_conditional_MSH" in r else r["shared_MSH_conditional_TV"],r["shared_conditional_habitat_shapley"]],[.7,0,0,0],atol=TOL)
    assert r["shared_conditional_soil_shapley"]>0
    # Missing support cannot be counted as explained, even with perfect transfer on retained cells.
    hab1=hab.copy();hab1[:100]="UNKNOWN"
    out={k:[] for k in ("cell","scores","coverage")}
    summarize({},[np.full(n,"B4")]*2,[soil]*2,[hab,hab1],[label]*2,
       [np.full(n,1/n)]*2,[np.arange(n),np.arange(n)+n],out)
    r=out["scores"][0];np.testing.assert_allclose(r["target_retained"],.75,atol=TOL)
    np.testing.assert_allclose(r["MSH_full_conditional_hi"],.25,atol=TOL)
    # Full compute path with original-style labels and both year panels.
    rng=np.random.default_rng(71);n=960
    frames=[];arms=[];u=[];bio=[]
    for j in range(2):
        f=pd.DataFrame(dict(observed_on=np.where(np.arange(n)%2,"2019-06-01","2020-06-01"),
           habitat_3x3=np.resize(np.array(F.BANDS),n),soil_class=np.resize(["P0C0","P1C1","UNKNOWN"],n),
           biocode=np.where(np.arange(n)%2,"B4","B5")))
        frames.append(f);arms.append(dict(w=np.full(n,1/n),labels=rng.integers(0,3,(n,3))))
        u.append(np.arange(n)+n*j);bio.append(rng.integers(0,3,n))
    out={k:[] for k in ("cell","scores","coverage")}
    for panel in ("all_years","2019"):compute(dict(scale="all"),arms,frames,u,bio,"habitat_3x3",panel,out)
    assert len(out["scores"])==16 and len(out["coverage"])==4
    print("PASS fixed soil strata, exact missing-mass bounds, factorial identities and full compute path",flush=True)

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
        for scale in SCALES:
            for panel in ("all_years","2019"):
                compute(key,arms,(frame0,frame1),(u0,u1),bio,scale,panel,out)



def main():
    self_test()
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
    grids,soil_receipt=soil_prepared()
    total=0;out={k:[] for k in ("coverage","cell","scores","replay","eco_coverage")};replays=[]
    for sp,g in wild.groupby("taxon_name",sort=True):
        env,_=N._background_species_audit(auth,land.dropna(subset=list(N.VARIABLES)),sp,land)
        sn,si,_,x,t=T.cohort(sp,g.sort_values("obs_id",kind="stable"),env,ref_ids)
        assert (len(sn),len(si))=={"Cirsium arvense":(45875,40577),"Cirsium vulgare":(30560,44077)}[sp]
        sn,si=sn.copy(),si.copy()
        for f in (sn,si):
            f["ecocode"],f["biocode"],f["eco_status"]=E.assign(f,eco)
            vals,inside=F.sample_local(path,f)
            for s,v in zip(F.SCALES,vals):f[s]=v
            f['soil_class']=soil_class(S.assign(f,grids))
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
    tabs={k:pd.DataFrame(v) for k,v in out.items()};tabs["D1_replay"]=pd.DataFrame(replays)
    for k,d in tabs.items():
        assert len(d)>0,(k,"EMPTY_OUTPUT")
        assert not set(d)&{"obs_id","user_id","latitude","longitude","observed_on"}
        d.to_csv(OUT/(k+".csv"),index=False)
    receipt=dict(status="COMPLETE_JOINT_SOIL_HABITAT",source=total,rows={k:len(v) for k,v in tabs.items()},
        source_receipt=source,lc100_receipt=lc,soil_receipt=soil_receipt,max_replay=float(tabs["replay"].max_abs_error.max()),
        aggregate_only=True,no_regional_eligibility_filter=True,competition_measured=False,edge_field_validated=False,area_opportunity_tested=False)
    (OUT/"receipt.json").write_text(json.dumps(receipt,indent=2,allow_nan=False)+"\n")
    print(json.dumps(receipt,indent=2),flush=True)
if __name__=="__main__":
    if "--self-test" in sys.argv:self_test()
    elif "--prepare" in sys.argv:
        S.prepare();soil_prepared();F.prepare()
    else:main()
