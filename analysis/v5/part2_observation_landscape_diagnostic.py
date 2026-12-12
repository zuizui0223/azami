"""Own-source observation-landscape diagnostic; not ecological absence or true effort."""
import hashlib,json,sys
from pathlib import Path
from zipfile import ZipFile
import numpy as np
import pandas as pd
from analysis.v5 import part2_land_use_climate_opportunity as L
from analysis.v5 import part2_spatial_marked_sdm_transfer as M
P,D,E,A,N,T,G,U=L.P,L.D,L.E,L.A,L.N,L.T,L.G,L.U
OUT=A.ROOT/"part2_observation_landscape_diagnostic"
SHA295="3f38463a5dc12328ca471671ecc8e525a5906a9c958440bbeb31be0ae1480b85"
SOURCES=("joint_measured","all_wild","area","nonfocal")
MODELS=("area_opportunity","proxy_opportunity","area_native_use","proxy_native_use")
TOL=D.TOL
CLASSES=L.CLASSES

def prepare():
    L.prepare()
    r=json.loads((L.TEMP/"source_receipt.json").read_text())
    assert r["crop"]["sha256"]=="8c816f54d856c3d130e2d761f17725dea858972bd265e71cc6534ea2833bd89f"
    assert r["built"]["sha256"]=="d61ce2e88cf7441b062c0fbd9624c98618c682f4f6bee5522663669d4cd11fe0"
    assert r["grid_sha256"]=="67eb971358cf68ddcc8661b66e9f857ab8ed5c10c89d4e6065f93fd5d64884c1"

def readprior():
    f=A.ROOT/"private/pr295_reference.zip"
    assert hashlib.sha256(f.read_bytes()).hexdigest()==SHA295
    with ZipFile(f) as z:
        assert z.testzip() is None
        r=json.load(z.open("receipt.json"));assert r["source"]==161089 and r["aggregate_only"]
        v=pd.read_csv(z.open("classes.csv"))
    return v[(v.status!="model_mass")&(v.background=="full_WCVP")].set_index(["species","weight","biome","landscape"])

def weights(f,source,mode):
    if not len(f):return np.empty(0)
    if source=="area":return D.normalize(f._area_weight.to_numpy(float))
    return G.weight(f.user_id.astype(str).to_numpy(),"observer" if source=="nonfocal" else mode)

def select(f,source,h,mode):
    if h>=0 and source!="area":
        keep=(f._half.to_numpy()==(1-h if source=="nonfocal" else h))
        f=f.loc[keep]
    f=f.copy();f["_w"]=weights(f,source,mode)
    return f

def conditional(f,biome):
    return f.loc[f.biocode.eq(biome)]

def mass_rows(meta,f,out):
    w=f._w.to_numpy(float);g=f.landscape.to_numpy(str);total=float(w.sum())
    source=meta["source"]
    u=f.user_id.astype(str).to_numpy() if source!="area" else None
    for name in CLASSES:
        k=g==name;v=float(w[k].sum())
        row=dict(**meta,landscape=name,records=int(k.sum()),group_records=len(f),group_global_mass=total,
            mass=v/total if total>0 else np.nan,status="descriptive" if total>0 else "empty_context")
        if u is not None:row["observers"]=int(len(np.unique(u[k])))
        out.append(row)
    if total>0:np.testing.assert_allclose(sum(r["mass"] for r in out[-len(CLASSES):]),1.,atol=TOL)

def predictions(p,b0,b1,c0,c1,mask):
    return (D.normalize(b1*mask),D.normalize(c1*mask),
            D.transfer(p,b0,b1,mask),D.transfer(p,c0,c1,mask))

def compare(meta,n,i,a,b,c,d):
    # a,b: area; c,d: independent observer-equal nonfocal proxy.
    row=dict(**meta,status="insufficient_background")
    for name,f in zip(("native","target","native_area","target_area","native_proxy","target_proxy"),(n,i,a,b,c,d)):
        row[name+"_records"]=len(f)
        if "user_id" in f:row[name+"_observers"]=int(f.user_id.nunique())
    if min(len(a),len(b),len(c),len(d))<D.MIN_BG:return row
    if min(c.user_id.nunique(),d.user_id.nunique())<D.MIN_OBS_ESS:
        row["status"]="insufficient_proxy_observers";return row
    if min(len(n),len(i))<D.MIN_ESS or min(n.user_id.nunique(),i.user_id.nunique())<D.MIN_OBS_ESS:
        row["status"]="insufficient_focal";return row
    coords=[f[["pc0","pc1","pc2"]].to_numpy(float) for f in (n,i,a,b,c,d)]
    extent=D.bounds(np.vstack(coords))
    try:
        lat=[D.Lattice(x,f._w.to_numpy(float),extent) for x,f in zip(coords,(n,i,a,b,c,d))]
    except ValueError as e:
        if "lattice memory gate" not in str(e):raise
        row["status"]="lattice_memory_gate";return row
    p,q,b0,b1,c0,c1=[v.p for v in lat]
    m1,_,_,_=D.analog(b0,b1);m2,_,_,_=D.analog(c0,c1);mask=m1&m2
    masses=[float((v.p*mask).sum()) for v in lat]
    for name,val in zip(("native","target","native_area","target_area","native_proxy","target_proxy"),masses):
        row[name+"_analogue_mass"]=val
    row["analogue_cells"]=int(mask.sum())
    if min(masses)<=1e-12:
        row["status"]="insufficient_common_mass";return row
    for idx,f,name in ((0,n,"native"),(1,i,"target"),(4,c,"native_proxy"),(5,d,"target_proxy")):
        v=lat[idx];a0=D.C.adjoint(v,mask.astype(float))
        np.testing.assert_allclose(v.w@a0,masses[idx],atol=TOL)
        ess=D.effective(v.w*a0/masses[idx],f.user_id.astype(str).to_numpy())
        row[name+"_record_ESS"],row[name+"_observer_ESS"]=map(float,ess)
        if not D.adequate(ess):
            row["status"]="insufficient_common_ESS";return row
    t=masses[1];target=D.normalize(q*mask)
    row.update(status="descriptive",target_retained_global_mass=float(i._w.sum()*t),
               raw_focal_common_TV=D.tv(D.normalize(p*mask),target))
    for name,v in zip(MODELS,predictions(p,b0,b1,c0,c1,mask)):
        row[name+"_TV"]=D.tv(v,target)
        lo,hi=P.full_bounds(t*v,q,t)
        row[name+"_full_lower"]=lo;row[name+"_full_upper"]=hi
    return row

def self_test():
    b0=np.array([.7,.2,.1]);b1=np.array([.1,.4,.5]);c0=np.array([.2,.3,.5]);c1=np.array([.5,.4,.1])
    p=D.normalize(b0*np.array([2.,1.,3.]));m=np.ones(3,bool)
    pred=predictions(p,b0,b1,c0,c1,m)
    np.testing.assert_allclose(pred[2],D.normalize(b1*np.array([2.,1.,3.])),atol=TOL)
    for v in pred:np.testing.assert_allclose(v.sum(),1.,atol=TOL)
    # All landscape labels, including unknown, preserve total mass.
    f=pd.DataFrame(dict(landscape=list(CLASSES),_w=np.ones(5)/5,user_id=[str(i) for i in range(5)]))
    out=[];mass_rows(dict(source="joint_measured"),f,out)
    assert len(out)==5
    np.testing.assert_allclose([r["mass"] for r in out],.2,atol=TOL)
    print("PASS common-support transport and landscape mass identity",flush=True)

def main():
    self_test();OUT.mkdir(parents=True,exist_ok=False);T.OUT=OUT
    prior=readprior()
    rec=json.loads((L.TEMP/"source_receipt.json").read_text())
    f=L.TEMP/"grid.npz";assert hashlib.sha256(f.read_bytes()).hexdigest()==rec["grid_sha256"]
    assert rec["grid_sha256"]=="67eb971358cf68ddcc8661b66e9f857ab8ed5c10c89d4e6065f93fd5d64884c1"
    with np.load(f) as z:grids=(z["crop"],z["built"])
    eco,es=E.load_ecoregions();assert es["sha256"]==P.SHA_ECO
    auth=A.authority_source((A.ROOT/"private/authority350.zip").read_bytes())
    wild=pd.read_csv(A.ROOT/"private/focal_wild.csv.gz",dtype={"obs_id":str,"user_id":str},low_memory=False)
    eff=pd.read_csv(M.EFF,dtype={"obs_id":str,"user_id":str,"tdwg_level3_code":str},low_memory=False)
    assert len(wild)==297622 and wild.obs_id.is_unique and eff.obs_id.is_unique
    assert not np.intersect1d(wild.obs_id,eff.obs_id).size
    land=A.background_mesh(auth);n=len(wild)
    xy=pd.concat((wild[["latitude","longitude"]],eff[["latitude","longitude"]]),ignore_index=True)
    xy,land,_=A.apply_original_five_CHELSA(xy,land,source_meta=Path("analysis/v4/environment_source_metadata.json"),work=A.ROOT/"private/rasters")
    wild[list(A.AXES)]=xy.iloc[:n][list(A.AXES)].to_numpy(float)
    eff[list(A.AXES)]=xy.iloc[n:][list(A.AXES)].to_numpy(float);del xy
    eff=eff.dropna(subset=list(A.AXES)).copy();assert len(eff)==172478
    wild["_cell"]=A.angular_cells(wild.latitude,wild.longitude)
    ref_ids=wild.sort_values("obs_id").drop_duplicates(["taxon_name","range_state","_cell","user_id"]).obs_id
    assert len(ref_ids)==144178
    measured=A.load_three_axis(A.ROOT/"private/original-measured.csv.gz")
    wild=wild.drop(columns=[k for k in measured if k!="obs_id"],errors="ignore").merge(measured,on="obs_id",how="left",validate="one_to_one")
    masses=[];scores=[];coverage=[];replay=[];total=0
    for sp,g in wild.groupby("taxon_name",sort=True):
        env,_=N._background_species_audit(auth,land.dropna(subset=list(N.VARIABLES)),sp,land)
        sn,si,_,x,t=T.cohort(sp,g.sort_values("obs_id",kind="stable"),env,ref_ids)
        assert (len(sn),len(si))=={"Cirsium arvense":(45875,40577),"Cirsium vulgare":(30560,44077)}[sp]
        total+=len(sn)+len(si)
        # Apply the exact original S2 native PC3 basis to every climate-complete roster.
        e,env=D.scale_annual(sn,si,env,x,t)
        raw=sn[list(A.AXES)].to_numpy(float);mu=raw.mean(0);sd=raw.std(0)
        _,_,V=np.linalg.svd(x,full_matrices=False);sc=(x@V[:3].T).std(0)
        def transform(f):
            z=(f[list(A.AXES)].to_numpy(float)-mu)/sd@V[:3].T/sc
            assert np.isfinite(z).all()
            f=f.copy();f[["pc0","pc1","pc2"]]=z
            f["ecocode"],f["biocode"],f["eco_status"]=E.assign(f,eco)
            f["landscape"]=L.assign(f,grids)
            if "user_id" in f:f["_half"]=M.observer_fold(f)
            return f
        n0,i0=transform(sn),transform(si)
        np.testing.assert_allclose(np.vstack((n0[["pc0","pc1","pc2"]],i0[["pc0","pc1","pc2"]])),e,atol=TOL)
        ab=tuple(transform(env.loc[env._range.eq(a)]) for a in ("native","introduced"))
        gb=tuple(transform(g.loc[g.range_state.eq(a)].dropna(subset=list(A.AXES)+["user_id"])) for a in ("native","introduced"))
        eb=tuple(transform(eff.loc[eff.tdwg_level3_code.isin(set(f.TDWG_code.astype(str)))]) for f in ab)
        src=dict(joint_measured=(n0,i0),all_wild=gb,area=ab,nonfocal=eb)
        for name,frames in src.items():
            for arm,f in zip(("reference","target"),frames):
                coverage.append(dict(species=sp,source=name,arm=arm,records=len(f),
                    known_landscape=int(f.landscape.ne("UNKNOWN").sum()),known_biome=int(f.biocode.ne("UNKNOWN").sum())))
        for mode in U.MODES:
            # Full roster landscape mass: replay original PR295 before observer split.
            for h in (-1,0,1):
                fs={name:tuple(select(f,name,h,mode) for f in frames) for name,frames in src.items()}
                for b in P.BIOMES:
                    for name,frames in fs.items():
                        for arm,f in zip(("reference","target"),frames):
                            key=dict(species=sp,weight=mode,half=h,biome=b,source=name,arm=arm)
                            mass_rows(key,conditional(f,b),masses)
                            if h==-1 and name in ("joint_measured","area"):
                                for rr in masses[-len(CLASSES):]:
                                    old=prior.loc[(sp,mode,b,rr["landscape"])]
                                    col=arm+("_occurrence_mass" if name=="joint_measured" else "_background_mass")
                                    if old.status!="parent_unsupported":
                                        err=abs(float(rr["mass"])-float(old[col]));assert err<TOL,(key,err)
                                        replay.append(dict(**key,landscape=rr["landscape"],absolute_error=err))
                if h<0:continue
                # Training on opposite focal observers, proxy also excludes all test observers.
                for name in ("joint_measured","all_wild"):
                    train=select(src[name][0],name,1-h,mode)
                    target=fs[name][1]
                    c,d=fs["nonfocal"];a,b=fs["area"]
                    for ff in (train,c,d):
                        assert not np.intersect1d(ff.user_id.astype(str),target.user_id.astype(str)).size
                    for habitat in P.BIOMES[:-1]:
                        args=[conditional(f,habitat) for f in (train,target,a,b,c,d)]
                        scores.append(compare(dict(species=sp,weight=mode,half=h,biome=habitat,cohort=name),*args))
        print(sp,"observation landscape diagnostic complete",flush=True)
    assert total==161089 and len(scores)==224 and len(masses)==7200
    tabs={"landscape_mass":pd.DataFrame(masses),"climate_scores":pd.DataFrame(scores),
          "coverage":pd.DataFrame(coverage),"replay":pd.DataFrame(replay)}
    for k,d in tabs.items():
        assert not set(d)&{"obs_id","user_id","latitude","longitude","observed_on","cell_id"}
        d.to_csv(OUT/(k+".csv"),index=False)
    r=dict(status="COMPLETE",source=total,nonfocal_complete=len(eff),aggregate_only=True,
           external_experiment=False,fitness_estimated=False,source_receipt=rec,
           rows={k:len(v) for k,v in tabs.items()},max_replay=float(tabs["replay"].absolute_error.max()),
           interpretation="observation-background sensitivity, not measured effort")
    (OUT/"receipt.json").write_text(json.dumps(r,indent=2,allow_nan=False)+"\n")
    print(json.dumps(r,indent=2),flush=True)
if __name__=="__main__":
    if "--self-test" in sys.argv:self_test()
    elif "--prepare" in sys.argv:prepare()
    else:main()
