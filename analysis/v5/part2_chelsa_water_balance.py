"""Fixed CHELSA atmospheric water balance; NOT soil moisture."""
import hashlib,json,sys,time
from pathlib import Path
from zipfile import ZipFile
import numpy as np
import pandas as pd
from analysis.v5 import part2_seasonal_opportunity_transfer as S
P,D,E,A,N,T,G,U,M=S.P,S.D,S.E,S.A,S.N,S.T,S.G,S.U,S.M
OUT=A.ROOT/"part2_chelsa_water_balance"
TEMP=A.ROOT/"temp"/"chelsa_water_balance"
REF=A.ROOT/"public"/"pr268_water_reference.zip"
REF_SHA="d321cdac01b5c6492b4ecad9c7387e05b7c5f3fd52c65033e573f5f841eb339a"
MODELS=("area","annual","water","water_calibrated")
CONTEXTS=S.CONTEXTS
TOL,EPS=S.TOL,S.EPS
SHA293=S.SHA293
VARS=("pr","pet")

def water_indices(pr,pet):
    assert pr.shape==pet.shape and pr.shape[0]==12
    ok=np.isfinite(pr).all(axis=0)&np.isfinite(pet).all(axis=0)
    d=np.sum(np.maximum(pet-pr,0.),axis=0);b=np.sum(pr-pet,axis=0)
    d=np.where(ok,d,np.nan);b=np.where(ok,b,np.nan)
    assert np.all(d[ok]>=0) and np.all(d[ok]+b[ok]>=-1e-7)
    return d,b

def prior():
    assert hashlib.sha256(REF.read_bytes()).hexdigest()==REF_SHA
    with ZipFile(REF) as z:
        assert z.testzip() is None
        rec=json.load(z.open("climate_receipt.json"))
    assert rec["product"]=="CHELSA v2.1 climatologies 1981-2010" and rec["physical_unit"]=="kg m-2 month-1"
    m={(r["variable"],int(r["month"])):r for r in rec["layers"]}
    assert len(rec["layers"])==len(m)==24 and set(m)=={(v,i) for v in VARS for i in range(1,13)}
    return m

def retrieve(old,path):
    import requests
    h=hashlib.sha256();n=0;start=time.monotonic()
    tmp=path.with_suffix(".tif.part")
    try:
        with requests.get(old["url"],stream=True,timeout=(30,120),headers={"Accept-Encoding":"identity"}) as r:
            r.raise_for_status()
            with tmp.open("wb") as f:
                for b in r.iter_content(1<<20):
                    if not b:continue
                    n+=len(b);assert n<=int(old["download_bytes"]) and time.monotonic()-start<900
                    h.update(b);f.write(b)
            if r.headers.get("Content-Length") and r.headers.get("Content-Encoding","identity")=="identity":
                assert n==int(r.headers["Content-Length"])
            final=r.url
        assert n==int(old["download_bytes"]) and h.hexdigest()==old["download_sha256"],"PR268 source byte mismatch"
        tmp.replace(path)
        return dict(url=old["url"],final_url=final,bytes=n,sha256=h.hexdigest(),previous_sha256=old["download_sha256"])
    finally:tmp.unlink(missing_ok=True)

def aggregate(path,old):
    import rasterio
    from rasterio.transform import from_origin
    from rasterio.warp import reproject,Resampling
    with rasterio.open(path) as src:
        assert src.count==1 and src.crs.to_epsg()==4326
        assert (src.width,src.height)==(old["width"],old["height"])
        np.testing.assert_allclose(list(src.transform)[:6],old["transform"],atol=1e-9,rtol=0)
        assert src.dtypes[0]==old["source_dtype"] and float(src.nodata)==float(old["source_nodata"])
        tags=src.tags()
        assert tags.get("variable")==old["variable"] and tags.get("datetime")=="1981-2010"
        assert tags.get("variable_unit")=="kg m-2 month-1"
        # Byte identity verifies the archived source encoding. Average raw encoded values first;
        # the archived linear scale and offset commute with averaging.
        q=np.full((360,720),np.nan,dtype=np.float32)
        reproject(source=rasterio.band(src,1),destination=q,src_transform=src.transform,src_crs=src.crs,
            src_nodata=src.nodata,dst_transform=from_origin(-180,90,.5,.5),dst_crs="EPSG:4326",
            dst_nodata=np.nan,resampling=Resampling.average,num_threads=2,warp_mem_limit=256)
        v=q.astype(float)*float(old["scale"])+float(old["offset"])
        ok=np.isfinite(v);assert ok.sum()>10000 and np.min(v[ok])>=0
        return v,dict(variable=old["variable"],month=old["month"],scale=old["scale"],offset=old["offset"],
                      coarse_valid_cells=int(ok.sum()),coarse_range=[float(v[ok].min()),float(v[ok].max())],
                      source_nodata=old["source_nodata"],source_shape=[src.height,src.width],units="mm per month")

def prepare():
    TEMP.mkdir(parents=True,exist_ok=True)
    rec=dict(status="SOURCE_NOT_READY",product="CHELSA v2.1 monthly climatologies",period="1981-2010",
        previous_aggregate_sha256=REF_SHA,layers=[],soil_moisture_measured=False)
    try:
        m=prior();g={v:[] for v in VARS}
        for month in range(1,13):
            for k in VARS:
                old=m[k,month];path=TEMP/f"{k}_{month:02d}.tif"
                try:
                    r=retrieve(old,path);v,s=aggregate(path,old)
                    g[k].append(v);rec["layers"].append(dict(**r,**s))
                    print(k,month,r["sha256"],s["coarse_valid_cells"],flush=True)
                finally:path.unlink(missing_ok=True)
        d,b=water_indices(np.stack(g["pr"]),np.stack(g["pet"]))
        valid=np.isfinite(d)&np.isfinite(b)
        rec["joint_grid_valid_cells"]=int(valid.sum())
        assert valid.sum()>10000
        np.savez_compressed(TEMP/"water_grid.npz",deficit=d,balance=b)
        rec["grid_sha256"]=hashlib.sha256((TEMP/"water_grid.npz").read_bytes()).hexdigest()
        rec["status"]="SOURCE_READY"
        rec["metrics"]=["sum(max(PET-pr,0))","sum(pr-PET)"]
    except Exception as e:
        rec["error_type"]=type(e).__name__;rec["error"]=str(e)[:2000]
        raise
    finally:
        (TEMP/"source_receipt.json").write_text(json.dumps(rec,indent=2,allow_nan=False)+"\n")
        print(json.dumps(rec,indent=2),flush=True)

def assign(frame,grids):
    lat=frame.latitude.to_numpy(float);lon=frame.longitude.to_numpy(float)
    good=np.isfinite(lat)&np.isfinite(lon)&(abs(lat)<=90)&(abs(lon)<=180)
    out=np.full((len(frame),2),np.nan)
    row=np.clip(np.floor((90-lat[good])*2).astype(int),0,359)
    col=np.clip(np.floor(((lon[good]+180)%360)*2).astype(int),0,719)
    out[good]=np.column_stack([v[row,col] for v in grids])
    return out

def select(f,h,mode,area=False):
    return S.select(f,h,mode,area=area)

def compare(meta,frames):
    names=("native","target","native_area","target_area")
    row=dict(**meta,status="insufficient_complete_support")
    parts=[];base=[];valid=[]
    for name,f in zip(names,frames):
        r=float(f._w.sum());base.append(r)
        g=f.loc[f._valid].copy();v=float(g._w.sum());valid.append(v);parts.append(g)
        row.update({name+"_records":len(f),name+"_complete":len(g),name+"_global_mass":r,
                    name+"_complete_global_mass":v,name+"_complete_fraction":v/r if r>0 else np.nan})
        if "user_id" in f:row[name+"_complete_observers"]=int(g.user_id.nunique())
    n,i,a,b=parts
    if min(len(a),len(b))<D.MIN_BG:return row
    if min(len(n),len(i))<D.MIN_ESS or min(n.user_id.nunique(),i.user_id.nunique())<D.MIN_OBS_ESS:return row
    if min(valid)<=EPS:return row
    w=[D.normalize(f._w.to_numpy(float)) for f in parts]
    annual=[f[["pc0","pc1","pc2"]].to_numpy(float) for f in parts]
    water=[np.column_stack((f[["water0","water1"]].to_numpy(float),np.zeros(len(f)))) for f in parts]
    try:
        exa=S.extent(np.vstack(annual));exs=S.extent(np.vstack(water))
    except ValueError as e:
        if "lattice memory gate" not in str(e):raise
        row["status"]="lattice_memory_gate";return row
    AL=[D.Lattice(v,ww,exa) for v,ww in zip(annual,w)]
    SL=[D.Lattice(v,ww,exs) for v,ww in zip(water,w)]
    row.update(raw_annual_TV=D.tv(AL[0].p,AL[1].p),raw_water_TV=D.tv(SL[0].p,SL[1].p))
    # Use a genuinely two-dimensional water HDR, not the padded third-axis HDR.
    hA=S.hdr(AL[0].p)
    h2=S.hdr(SL[0].p.sum(axis=2))
    hW=np.broadcast_to(h2[:,:,None],SL[0].shape).astype(float)
    core=D.C.adjoint(AL[1],hA.astype(float))
    wh=[D.C.adjoint(L,hW) for L in SL]
    for name,ww,v,sl,f0 in zip(names,w,wh,SL,parts):
        mm=float(ww@v);P.check(mm,float(sl.p.sum(axis=2)[h2].sum()))
        row[name+"_native_water_HDR_mass"]=mm
        phys=f0[["water_def_mm","water_annual_balance_mm"]].to_numpy(float)
        mu=ww@phys;va=ww@((phys-mu)**2)
        for j,k in enumerate(("deficit_mm","net_balance_mm")):
            row[name+"_"+k+"_mean"]=float(mu[j])
            row[name+"_"+k+"_variance"]=float(va[j])
    c=float(w[1]@core);P.check(c,float(AL[1].p[hA].sum()))
    row["target_annual_core_mass"]=c;row["target_annual_exterior_mass"]=1-c
    total=0.
    for name,ww in (("core",w[1]*core),("exterior",w[1]*(1-core))):
        mass0=float(ww.sum());v=float(ww@wh[1]);total+=v
        row[name+"_water_HDR_joint_mass"]=v
        if mass0>EPS:
            ef=D.effective(ww,i.user_id.astype(str).to_numpy())
            row[name+"_record_ESS"],row[name+"_observer_ESS"]=map(float,ef)
            if D.adequate(ef):row[name+"_water_HDR_conditional_mass"]=v/mass0
    P.check(total,row["target_native_water_HDR_mass"])
    sm,_,_,_=D.analog(SL[2].p,SL[3].p)
    if not sm.any():
        row["status"]="no_common_water_mass";return row
    site=[D.C.adjoint(L,sm.astype(float)) for L in SL]
    mass=np.array([ww@v for ww,v in zip(w,site)])
    for name,v,sl in zip(names,mass,SL):
        row[name+"_water_support_mass"]=float(v);P.check(v,float((sl.p*sm).sum()))
    if mass.min()<=EPS:
        row["status"]="no_common_water_mass";return row
    aa=[L.smooth(v)/m for L,v,m in zip(AL,site,mass)]
    for v in aa:P.check(v.sum(),1.)
    # Native water use; fit from native focal and area, never target focal water.
    r=np.divide(SL[0].p,SL[2].p,out=np.zeros_like(SL[0].p),where=sm)
    peak=float(r.max());row["max_water_relative_use"]=peak
    if not np.isfinite(peak) or peak<=EPS:
        row["status"]="no_native_water_use";return row
    sw=[D.C.adjoint(L,r/peak) for L in SL[2:]]
    for u,v in zip(sw,site[2:]):assert np.max(u-v)<TOL
    gm=[float(ww@v) for ww,v in zip(w[2:],sw)]
    row.update(native_area_water_weighted_mass=gm[0],target_area_water_weighted_mass=gm[1])
    if min(gm)<=EPS:
        row["status"]="no_water_weighted_area";return row
    cc=[L.smooth(v)/m for L,v,m in zip(AL[2:],sw,gm)]
    for v in cc:P.check(v.sum(),1.)
    p,q,b0,b1=aa;h0,h1=cc
    m0,_,_,_=D.analog(b0,b1);m1,_,_,_=D.analog(h0,h1);am=m0&m1
    row["annual_analogue_cells"]=int(am.sum())
    if not am.any():
        row["status"]="no_common_annual_mass";return row
    av=[D.C.adjoint(L,am.astype(float)) for L in AL]
    joint=np.array([ww@(u*v) for ww,u,v in zip(w,site,av)])
    for name,v,pp,m in zip(names,joint,aa,mass):
        row[name+"_joint_support_mass"]=float(v);P.check(v,m*float((pp*am).sum()))
    if joint.min()<=EPS:
        row["status"]="no_common_annual_mass";return row
    for j in (0,1):
        f=parts[j];ef=D.effective(w[j]*site[j]*av[j]/joint[j],f.user_id.astype(str).to_numpy())
        row[names[j]+"_joint_record_ESS"],row[names[j]+"_joint_observer_ESS"]=map(float,ef)
        if not D.adequate(ef):
            row["status"]="insufficient_joint_ESS";return row
    for j,name in enumerate(("native","target")):
        v=w[j+2]*sw[j]*av[j+2]
        s=float(v.sum());row[name+"_water_weighted_joint_mass"]=s
        if s<=EPS:
            row["status"]="no_water_weighted_joint_mass";return row
        row[name+"_water_weighted_background_ESS"]=float(s*s/(v@v))
        if row[name+"_water_weighted_background_ESS"]<D.MIN_ESS-TOL:
            row["status"]="insufficient_water_weighted_background_ESS";return row
    target=D.normalize(q*am);alpha=float(joint[1])
    assert np.max(alpha*target-AL[1].p)<TOL
    pred=[D.normalize(b1*am),D.transfer(p,b0,b1,am),D.normalize(h1*am),D.transfer(p,h0,h1,am)]
    # M3 exactly reconstructs native annual occupancy, without multiplying climate preference twice.
    cal=D.transfer(p,h0,h0,am)
    err=float(np.max(np.abs(cal-D.normalize(p*am))));assert err<TOL
    f=float(valid[1]/base[1])
    row.update(status="descriptive",native_calibration_max_error=err,
               target_retained_global_mass=float(valid[1]*alpha),target_retained_context_mass=f*alpha,
               raw_common_annual_TV=D.tv(D.normalize(p*am),target))
    for name,v in zip(MODELS,pred):
        row[name+"_TV"]=D.tv(v,target)
        lo,hi=P.full_bounds(alpha*v,AL[1].p,alpha)
        row[name+"_complete_full_lower"]=lo;row[name+"_complete_full_upper"]=hi
        row[name+"_original_lower"]=max(0.,f*lo-(1-f))
        row[name+"_original_upper"]=min(1.,f*hi+1-f)
    row["water_increment"]=row["annual_TV"]-row["water_calibrated_TV"]
    row["water_only_gain"]=row["area_TV"]-row["water_TV"]
    row["climate_increment_after_water"]=row["water_TV"]-row["water_calibrated_TV"]
    return row

def self_test():
    rng=np.random.default_rng(21);x=rng.normal(size=(240,3));s=rng.normal(size=(240,2))
    fs=[]
    for j in range(4):
        f=pd.DataFrame(x,columns=["pc0","pc1","pc2"]);f[["water0","water1"]]=s
        f[["water_def_mm","water_annual_balance_mm"]]=np.exp(s)*100.
        f["_valid"]=True;f["_w"]=1/240
        if j<2:f["user_id"]=[f"{j}-{k}" for k in range(240)]
        fs.append(f)
    r=compare({},fs);assert r["status"]=="descriptive",r
    P.check([r[n+"_TV"] for n in MODELS],0.)
    P.check(r["core_water_HDR_joint_mass"]+r["exterior_water_HDR_joint_mass"],r["target_native_water_HDR_mass"])
    # Water-response calibration is exact even with strongly changed climate-water association.
    p=np.array([.3,.4,.3]);a=np.array([.6,.1,.3]);b=np.array([.15,.5,.35]);m=np.ones(3,bool)
    P.check(D.transfer(p,a,a,m),p)
    P.check(D.transfer(p,a,b,m),D.normalize(p*b/a))
    z=np.full((360,720),7.)
    f=pd.DataFrame(dict(latitude=[0,90,-90,np.nan],longitude=[180,-180,0,0]))
    q=assign(f,(z,z*2));P.check(q[:3],[[7,14]]*3);assert np.isnan(q[-1]).all()
    pr=np.full((12,2),10.);pet=np.full((12,2),20.);pr[0,0]=40.
    d,b=water_indices(pr,pet)
    P.check(d,[110.,120.]);P.check(b,[-90.,-120.])
    pr[3,1]=np.nan;d,b=water_indices(pr,pet)
    assert np.isnan(d[1]) and np.isnan(b[1])
    print("PASS annual climate supply-demand indices, missing month gate, calibrated reconstruction",flush=True)

def main():
    self_test();OUT.mkdir(parents=True,exist_ok=False);T.OUT=OUT
    f=A.ROOT/"private/pr293_reference.zip";assert hashlib.sha256(f.read_bytes()).hexdigest()==SHA293
    with ZipFile(f) as z:
        assert z.testzip() is None
        old=pd.read_csv(z.open("summary.csv")).query('background=="full_WCVP"').set_index(["species","weight"])
        assert json.load(z.open("receipt.json"))["source"]==161089
    assert len(old)==4 and old.index.is_unique
    rec=json.loads((TEMP/"source_receipt.json").read_text())
    f=TEMP/"water_grid.npz";assert hashlib.sha256(f.read_bytes()).hexdigest()==rec["grid_sha256"]
    with np.load(f) as z:grids=(z["deficit"],z["balance"])
    eco,es=E.load_ecoregions();assert es["sha256"]==P.SHA_ECO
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

    out=[];coverage=[];replay=[];scales=[];total=0
    for sp,g in wild.groupby("taxon_name",sort=True):
        g=g.sort_values("obs_id",kind="stable").reset_index(drop=True)
        env,_=N._background_species_audit(auth,land.dropna(subset=list(N.VARIABLES)),sp,land)
        sn,si,_,x,t=T.cohort(sp,g,env,ref_ids);n,m=len(sn),len(si);total+=n+m
        assert (n,m)=={"Cirsium arvense":(45875,40577),"Cirsium vulgare":(30560,44077)}[sp]
        e,env=D.scale_annual(sn,si,env,x,t)
        raw=sn[list(A.AXES)].to_numpy(float);mu=raw.mean(0);sd=raw.std(0)
        _,_,V=np.linalg.svd(x,full_matrices=False);sc=(x@V[:3].T).std(0)
        g[["pc0","pc1","pc2"]]=((g[list(A.AXES)].to_numpy(float)-mu)/sd)@V[:3].T/sc
        j0=pd.Index(g.obs_id).get_indexer(sn.obs_id);j1=pd.Index(g.obs_id).get_indexer(si.obs_id)
        assert min(j0.min(),j1.min())>=0
        P.check(np.vstack((g.iloc[j0][["pc0","pc1","pc2"]],g.iloc[j1][["pc0","pc1","pc2"]])),e)
        for mode in U.MODES:
            w0=G.weight(sn.user_id.astype(str).to_numpy(),mode);w1=G.weight(si.user_id.astype(str).to_numpy(),mode)
            ex=D.bounds(e);p=D.Lattice(e[:n],w0,ex).p;q=D.Lattice(e[n:],w1,ex).p
            val=D.tv(p,q);err=abs(val-float(old.loc[(sp,mode),"raw_TV"]))
            assert err<TOL;replay.append(dict(species=sp,weight=mode,annual_TV=val,absolute_error=err))
        env=env.copy()
        ep=assign(env,grids);good=env._range.eq("native").to_numpy()&np.isfinite(ep).all(1)
        assert good.sum()>=D.MIN_BG
        aw=D.normalize(env.loc[good,"_area_weight"].to_numpy(float));sm=aw@ep[good]
        ss=np.sqrt(aw@((ep[good]-sm)**2));assert np.isfinite(ss).all() and (ss>EPS).all()
        scales.append(dict(species=sp,axes=["annual_potential_shortfall_mm","annual_net_atmospheric_balance_mm"],mean=sm.tolist(),sd=ss.tolist()))
        for f in (g,env):
            f["ecocode"],f["biocode"],f["eco_status"]=E.assign(f,eco)
            water=ep if f is env else assign(f,grids)
            f[["water0","water1"]]=(water-sm)/ss
            f[["water_def_mm","water_annual_balance_mm"]]=water
            f["_valid"]=np.isfinite(water).all(1)&np.isfinite(f[["pc0","pc1","pc2"]].to_numpy(float)).all(1)
        g["_half"]=M.observer_fold(g)
        src={"joint":(g.iloc[j0],g.iloc[j1]),"all_wild":tuple(g.loc[g.range_state.eq(a)] for a in ("native","introduced"))}
        bg=tuple(env.loc[env._range.eq(a)] for a in ("native","introduced"))
        for name,frames in list(src.items())+[("area",bg)]:
            for arm,f in zip(("native","introduced"),frames):
                coverage.append(dict(species=sp,cohort=name,arm=arm,records=len(f),complete=int(f._valid.sum()),
                    water_complete=int(np.isfinite(f[["water0","water1"]].to_numpy(float)).all(1).sum()),known_biome=int(f.biocode.ne("UNKNOWN").sum())))
        for cohort,frames in src.items():
            for mode in U.MODES:
                for h in (0,1):
                    a=select(frames[0],1-h,mode);b=select(frames[1],h,mode)
                    assert not np.intersect1d(a.user_id.astype(str),b.user_id.astype(str)).size
                    c,d=[select(f,-1,mode,area=True) for f in bg]
                    for context in CONTEXTS:
                        out.append(compare(dict(species=sp,cohort=cohort,weight=mode,half=h,context=context),
                                           [S.region(f,context) for f in (a,b,c,d)]))
        print(sp,"water opportunity reconstruction complete",flush=True)
    assert total==161089 and len(out)==240 and len(coverage)==12 and len(replay)==4
    tabs={"scores":pd.DataFrame(out),"coverage":pd.DataFrame(coverage),"replay":pd.DataFrame(replay)}
    for k,d in tabs.items():
        assert not set(d)&{"obs_id","user_id","latitude","longitude","observed_on","cell_id","_row"}
        d.to_csv(OUT/(k+".csv"),index=False)
    r=dict(status="COMPLETE",source=total,all_wild=len(wild),aggregate_only=True,external_experiment=False,
        fitness_estimated=False,water_source=rec,water_scales=scales,biome_source=es,rows={k:len(v) for k,v in tabs.items()},
        max_annual_replay=float(tabs["replay"].absolute_error.max()),
        interpretation="CHELSA atmospheric precipitation/PET balance; not soil moisture, AET, measured root water potential or physiology")
    (OUT/"receipt.json").write_text(json.dumps(r,indent=2,allow_nan=False)+"\n")
    print(json.dumps(r,indent=2),flush=True)
if __name__=="__main__":
    if "--self-test" in sys.argv:self_test()
    elif "--prepare" in sys.argv:prepare()
    else:main()
