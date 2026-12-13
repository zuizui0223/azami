"""Direct annual-climate reconstruction from preceding seasonal opportunity; no stage labels."""
import hashlib,json,sys
from pathlib import Path
from zipfile import ZipFile
import numpy as np
import pandas as pd
from analysis.v5 import part2_biome_climate_availability as P
from analysis.v5 import part2_spatial_marked_sdm_transfer as M
from analysis.v5 import seasonal_exposure as WC

D,E,A,N,T,G,U=P.D,P.E,P.A,P.N,P.T,P.G,P.U
OUT=A.ROOT/"part2_seasonal_opportunity_transfer"
TEMP=A.ROOT/"temp"/"seasonal_opportunity"
AXES=("tavg","prec","srad")
MODELS=("area","annual_native_use","uniform_season_use","dated_preseason_use")
CONTEXTS=("all",)+P.BIOMES[:-1]
TOL=D.TOL
EPS=1e-12
LIMIT=8_000_000
SHA293="1d7fda3b69c20644d3429d70cfadf85ecc545cdec2495b6d29e2969e4a36c470"

def windows(monthly):
    # Month m refers to the recorded month. The predictor uses only m-3..m-1.
    return np.stack([sum(np.roll(np.asarray(monthly[k],float),j,axis=1) for j in (1,2,3))/3. for k in AXES],axis=-1)

def prepare():
    TEMP.mkdir(parents=True,exist_ok=True)
    f=pd.DataFrame(dict(latitude=[40.,48.,-35.],longitude=[-100.,10.,149.]))
    x=WC.normals(f,TEMP)
    assert all(v.shape==(3,12) and np.isfinite(v).all() for v in x.values())
    print("PASS immutable WorldClim monthly source hashes and sample extraction",flush=True)

def months(f):
    d=pd.to_datetime(f.observed_on,format="mixed",errors="coerce",utc=True)
    return d.dt.month.fillna(0).to_numpy(int)-1

def extent(z):
    r=D.bounds(z)
    if np.prod(r[1]-r[0],dtype=np.int64)>LIMIT:
        raise ValueError("seasonal lattice memory gate")
    return r

def seasonal_lattice(x,w,ext):
    return D.Lattice(x.reshape(-1,3),np.repeat(w/12,12),ext)

def observed_lattice(x,month,w,ext):
    assert ((month>=0)&(month<12)).all()
    return D.Lattice(x[np.arange(len(x)),month],w,ext)

def site_adjoint(L,ratio,n):
    """All-month opportunity at a site. ratio must be in [0,1]."""
    v=D.C.adjoint(L,ratio).reshape(n,12).mean(1)
    P.check(L.w@np.repeat(v,12),np.sum(L.p*ratio))
    return v

def hdr(p):
    a=np.sort(p.ravel())[::-1];j=np.searchsorted(np.cumsum(a),.95)
    cut=a[j];assert cut>0
    m=p>=cut
    assert p[m].sum()>=.95-TOL
    return m

def select(f,h,mode,area=False):
    if not area:f=f.loc[f._half.eq(h)]
    f=f.copy()
    if not len(f):f["_w"]=np.empty(0)
    elif area:f["_w"]=D.normalize(f._area_weight.to_numpy(float))
    else:f["_w"]=G.weight(f.user_id.astype(str).to_numpy(),mode)
    return f

def region(f,b):
    return f if b=="all" else f.loc[f.biocode.eq(b)]

def compare(meta,frames,z):
    # Native/target focal, native/target WCVP area. Every model uses the same four frames.
    row=dict(**meta,status="insufficient_complete_support")
    parts=[];base=[];valid=[]
    for name,f in zip(("native","target","native_area","target_area"),frames):
        r=float(f._w.sum());base.append(r)
        g=f.loc[f._valid].copy();v=float(g._w.sum());valid.append(v);parts.append(g)
        row.update({name+"_records":len(f),name+"_complete":len(g),name+"_global_mass":r,
                    name+"_complete_global_mass":v,name+"_complete_fraction":v/r if r>0 else np.nan})
        if "user_id" in f:row[name+"_complete_observers"]=int(g.user_id.nunique())
    n,i,a,b=parts
    if min(len(a),len(b))<D.MIN_BG:return row
    if min(len(n),len(i))<D.MIN_ESS or min(n.user_id.nunique(),i.user_id.nunique())<D.MIN_OBS_ESS:return row
    if min(valid)<=EPS:return row
    for f in parts:assert np.isfinite(f._w).all()
    w=[D.normalize(f._w.to_numpy(float)) for f in parts]
    annual=[f[["pc0","pc1","pc2"]].to_numpy(float) for f in parts]
    season=[z[f._row.to_numpy(int)] for f in parts]
    try:
        exa=extent(np.vstack(annual));exs=extent(np.vstack([v.reshape(-1,3) for v in season]))
    except ValueError as e:
        if "lattice memory gate" not in str(e):raise
        row["status"]="lattice_memory_gate";return row
    # Original annual occupancy and pre-record climate diagnostics before support matching.
    A0,A1,B0,B1=[D.Lattice(v,ww,exa) for v,ww in zip(annual,w)]
    S0,S1,C0,C1=[seasonal_lattice(v,ww,exs) for v,ww in zip(season,w)]
    O0=observed_lattice(season[0],n._month.to_numpy(int),w[0],exs)
    O1=observed_lattice(season[1],i._month.to_numpy(int),w[1],exs)
    hA=hdr(A0.p);hS=hdr(O0.p)
    core=D.C.adjoint(A1,hA.astype(float));actual=D.C.adjoint(O1,hS.astype(float))
    possible=site_adjoint(S1,hS.astype(float),len(i))
    row.update(raw_annual_TV=D.tv(A0.p,A1.p),raw_preseason_TV=D.tv(O0.p,O1.p),
        native_annual_HDR_target_core_mass=float(w[1]@core),
        target_preseason_native_HDR_mass=float(w[1]@actual),
        target_mean_possible_window_HDR_mass=float(w[1]@possible))
    for name,ww in (("core",w[1]*core),("exterior",w[1]*(1-core))):
        mass=float(ww.sum())
        row[name+"_annual_mass"]=mass
        if mass>EPS:
            ef=D.effective(ww,i.user_id.astype(str).to_numpy())
            row[name+"_record_ESS"],row[name+"_observer_ESS"]=map(float,ef)
            if D.adequate(ef):
                row[name+"_preseason_HDR_mass"]=float(ww@actual/mass)
                row[name+"_possible_window_HDR_mass"]=float(ww@possible/mass)
    # Exact common seasonal support on both WCVP backgrounds.
    sm,_,_,_=D.analog(C0.p,C1.p)
    if not sm.any():
        row["status"]="no_common_seasonal_mass";return row
    smf=sm.astype(float)
    site=[site_adjoint(L,smf,len(f)) for L,f in zip((S0,S1,C0,C1),parts)]
    mass=np.array([ww@v for ww,v in zip(w,site)])
    for name,v in zip(("native","target","native_area","target_area"),mass):
        row[name+"_seasonal_support_mass"]=float(v)
    if mass.min()<=EPS:
        row["status"]="no_common_seasonal_mass";return row
    dated=D.C.adjoint(O0,smf);dm=float(O0.w@dated)
    row["native_dated_window_support_mass"]=dm
    if dm<=EPS:
        row["status"]="native_dated_window_unsupported";return row
    ess=D.effective(O0.w*dated/dm,n.user_id.astype(str).to_numpy())
    row["native_dated_record_ESS"],row["native_dated_observer_ESS"]=map(float,ess)
    if not D.adequate(ess):
        row["status"]="native_dated_window_ESS";return row
    AL=(A0,A1,B0,B1)
    aa=[L.smooth(v)/m for L,v,m in zip(AL,site,mass)]
    for p in aa:P.check(p.sum(),1.)
    p,q,bn,bi=aa
    am,_,_,_=D.analog(bn,bi)
    if not am.any():
        row["status"]="no_common_annual_mass";return row
    amf=am.astype(float)
    avail=[D.C.adjoint(L,amf) for L in AL]
    joint=np.array([ww@(u*v) for ww,u,v in zip(w,site,avail)])
    for name,v,pp,m in zip(("native","target","native_area","target_area"),joint,aa,mass):
        row[name+"_joint_support_mass"]=float(v)
        P.check(v,m*float((pp*am).sum()))
    if joint.min()<=EPS:
        row["status"]="no_common_annual_mass";return row
    for j,f in enumerate((n,i)):
        ef=D.effective(w[j]*site[j]*avail[j]/joint[j],f.user_id.astype(str).to_numpy())
        name=("native","target")[j]
        row[name+"_joint_record_ESS"],row[name+"_joint_observer_ESS"]=map(float,ef)
        if not D.adequate(ef):
            row["status"]="insufficient_joint_ESS";return row
    target=D.normalize(q*am);alpha=float(joint[1])
    # Weighted subset of the original target annual KDE, not a new observed sample.
    assert np.max(alpha*target-A1.p)<TOL
    pred=[D.normalize(bi*am),D.transfer(p,bn,bi,am)]
    for density in (S0.p,O0.p):
        r=np.divide(density,C0.p,out=np.zeros_like(density),where=sm)
        peak=float(r.max())
        if peak<=EPS:
            row["status"]="insufficient_model_mass";return row
        # Scaling cancels at normalization and makes the existing bounded adjoint exact.
        z1=site_adjoint(C1,r/peak,len(b))
        pp=B1.smooth(z1)*am
        if pp.sum()<=EPS:
            row["status"]="insufficient_model_mass";return row
        pred.append(D.normalize(pp))
    f=float(valid[1]/base[1])
    row.update(status="descriptive",target_retained_global_mass=float(valid[1]*alpha),
               target_retained_context_mass=f*alpha,
               raw_common_annual_TV=D.tv(D.normalize(p*am),target))
    for name,v in zip(MODELS,pred):
        row[name+"_TV"]=D.tv(v,target)
        lo,hi=P.full_bounds(alpha*v,A1.p,alpha)
        row[name+"_complete_full_lower"]=lo;row[name+"_complete_full_upper"]=hi
        # Conservatively allow arbitrary climate of incomplete observations.
        row[name+"_original_lower"]=max(0.,f*lo-(1-f))
        row[name+"_original_upper"]=min(1.,f*hi+1-f)
    return row

def self_test():
    m={k:np.arange(12,dtype=float)[None,:] for k in AXES}
    x=windows(m)
    P.check(x[0,0],[10.,10.,10.]);P.check(x[0,3],[1.,1.,1.])
    rng=np.random.default_rng(13);x=rng.normal(size=(240,3));z=np.repeat(x[:,None,:],12,axis=1)
    fs=[]
    for j in range(4):
        f=pd.DataFrame(x,columns=["pc0","pc1","pc2"])
        f["_row"]=np.arange(240);f["_valid"]=True;f["_month"]=np.arange(240)%12
        f["_w"]=1./240
        if j<2:f["user_id"]=[f"{j}-{i}" for i in range(240)]
        fs.append(f)
    r=compare({},fs,z);assert r["status"]=="descriptive",r
    P.check([r[m+"_TV"] for m in MODELS],0.)
    P.check(r["target_retained_context_mass"],r["target_joint_support_mass"])
    P.check(r["target_preseason_native_HDR_mass"],r["target_mean_possible_window_HDR_mass"])
    # Correct seasonal ratio integrals in a nonconstant monthly setting.
    v=rng.normal(size=(50,12,3));w=np.ones(50)/50
    L=seasonal_lattice(v,w,extent(v.reshape(-1,3)))
    h=hdr(L.p).astype(float);a=site_adjoint(L,h,50)
    P.check(w@a,np.sum(L.p*h))
    print("PASS circular prior-window indices, exact seasonal support, full annual transport and equal-response identity",flush=True)

def main():
    self_test();OUT.mkdir(parents=True,exist_ok=False);T.OUT=OUT
    f=A.ROOT/"private/pr293_reference.zip";assert hashlib.sha256(f.read_bytes()).hexdigest()==SHA293
    with ZipFile(f) as z:
        assert z.testzip() is None
        old=pd.read_csv(z.open("summary.csv")).query('background=="full_WCVP"').set_index(["species","weight"])
        assert json.load(z.open("receipt.json"))["source"]==161089
    assert len(old)==4 and old.index.is_unique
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
    TEMP.mkdir(parents=True,exist_ok=True)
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
        g["_row"]=np.arange(len(g));env=env.copy();env["_row"]=len(g)+np.arange(len(env))
        g["_month"]=months(g);g["_half"]=M.observer_fold(g)
        xy=pd.concat((g[["latitude","longitude"]],env[["latitude","longitude"]]),ignore_index=True)
        valid_coord=np.isfinite(xy.to_numpy(float)).all(1)&xy.latitude.between(-90,90)&xy.longitude.between(-180,180)
        zz=np.full((len(xy),12,3),np.nan)
        zz[valid_coord]=windows(WC.normals(xy.loc[valid_coord],TEMP))
        ok=np.isfinite(zz).all((1,2))
        native_env=env._range.eq("native").to_numpy()&ok[len(g):]
        assert native_env.sum()>=D.MIN_BG
        v=zz[len(g):][native_env];aw=D.normalize(env.loc[native_env,"_area_weight"].to_numpy(float))
        sm=np.einsum("n,nmk->k",aw,v)/12
        ss=np.sqrt(np.einsum("n,nmk->k",aw,(v-sm)**2)/12)
        assert np.isfinite(ss).all() and (ss>EPS).all()
        zz=(zz-sm)/ss
        scales.append(dict(species=sp,axes=list(AXES),mean=sm.tolist(),sd=ss.tolist()))
        for f,area in ((g,False),(env,True)):
            f["ecocode"],f["biocode"],f["eco_status"]=E.assign(f,eco)
            good=ok[f._row.to_numpy(int)]&np.isfinite(f[["pc0","pc1","pc2"]].to_numpy(float)).all(1)
            if not area:good&=f._month.to_numpy()>=0
            f["_valid"]=good
        src={"joint":(g.iloc[j0],g.iloc[j1]),
             "all_wild":tuple(g.loc[g.range_state.eq(a)] for a in ("native","introduced"))}
        bg=tuple(env.loc[env._range.eq(a)] for a in ("native","introduced"))
        for name,frames in list(src.items())+[("area",bg)]:
            for arm,f in zip(("native","introduced"),frames):
                coverage.append(dict(species=sp,cohort=name,arm=arm,records=len(f),complete=int(f._valid.sum()),
                    seasonal_complete=int(ok[f._row.to_numpy(int)].sum()),known_biome=int(f.biocode.ne("UNKNOWN").sum())))
        for cohort,frames in src.items():
            for mode in U.MODES:
                for h in (0,1):
                    a=select(frames[0],1-h,mode);b=select(frames[1],h,mode)
                    assert not np.intersect1d(a.user_id.astype(str),b.user_id.astype(str)).size
                    c,d=[select(f,-1,mode,area=True) for f in bg]
                    for context in CONTEXTS:
                        out.append(compare(dict(species=sp,cohort=cohort,weight=mode,half=h,context=context),
                                           [region(f,context) for f in (a,b,c,d)],zz))
        print(sp,"seasonal opportunity reconstruction complete",flush=True)
    assert total==161089 and len(out)==240 and len(coverage)==12 and len(replay)==4
    tabs={"scores":pd.DataFrame(out),"coverage":pd.DataFrame(coverage),"replay":pd.DataFrame(replay)}
    for k,d in tabs.items():
        assert not set(d)&{"obs_id","user_id","latitude","longitude","observed_on","cell_id","_row"}
        d.to_csv(OUT/(k+".csv"),index=False)
    r=dict(status="COMPLETE",source=total,all_wild=len(wild),aggregate_only=True,stage_validated=False,
        external_experiment=False,fitness_estimated=False,rows={k:len(v) for k,v in tabs.items()},
        WorldClim_hashes=WC.HASHES,biome_source=es,seasonal_scales=scales,
        max_annual_replay=float(tabs["replay"].absolute_error.max()),
        window="three calendar months before observation; 12 possible windows for spatial prediction")
    (OUT/"receipt.json").write_text(json.dumps(r,indent=2,allow_nan=False)+"\n")
    print(json.dumps(r,indent=2),flush=True)
if __name__=="__main__":
    if "--self-test" in sys.argv:self_test()
    elif "--prepare" in sys.argv:prepare()
    else:main()
