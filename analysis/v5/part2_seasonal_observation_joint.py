"""Joint seasonal-opportunity and observation-background diagnostic; fixed support."""
import hashlib,json,sys
from pathlib import Path
from zipfile import ZipFile
import numpy as np
import pandas as pd
from analysis.v5 import part2_seasonal_opportunity_transfer as S
P,D,E,A,N,T,G,U,M,WC=S.P,S.D,S.E,S.A,S.N,S.T,S.G,S.U,S.M,S.WC
OUT=A.ROOT/"part2_seasonal_observation_joint"
TEMP=S.TEMP
TOL,EPS=S.TOL,S.EPS
AXES,CONTEXTS,SHA293=S.AXES,S.CONTEXTS,S.SHA293
SHA297="3775f428a9e46c2b284523d8d1a3dc6e71fadbbdac244eb53a2c0b4f5ca62e0d"
KEY=["species","cohort","weight","half","context"]
BACKGROUNDS=("area","proxy")
USES=("opportunity","annual","uniform","dated")
MODELS=tuple(f"{b}_{u}" for b in BACKGROUNDS for u in USES)
windows,months,extent,select,region=S.windows,S.months,S.extent,S.select,S.region

def compare(meta,frames,z):
    row=dict(**meta,status="insufficient_complete_support")
    names=("native","target","native_area","target_area","native_proxy","target_proxy")
    parts=[];base=[];valid=[]
    for name,f in zip(names,frames):
        r=float(f._w.sum());base.append(r)
        g=f.loc[f._valid].copy();v=float(g._w.sum());valid.append(v);parts.append(g)
        row.update({name+"_records":len(f),name+"_complete":len(g),name+"_global_mass":r,
                    name+"_complete_global_mass":v,name+"_complete_fraction":v/r if r>0 else np.nan})
        if "user_id" in f:row[name+"_complete_observers"]=int(g.user_id.nunique())
    n,i,a,b,c,d=parts
    if min(len(f) for f in parts[2:])<D.MIN_BG:return row
    if min(len(n),len(i))<D.MIN_ESS or min(f.user_id.nunique() for f in (n,i,c,d))<D.MIN_OBS_ESS:return row
    if min(valid)<=EPS:return row
    w=[D.normalize(f._w.to_numpy(float)) for f in parts]
    annual=[f[["pc0","pc1","pc2"]].to_numpy(float) for f in parts]
    season=[z[f._row.to_numpy(int)] for f in parts]
    try:
        exa=extent(np.vstack(annual));exs=extent(np.vstack([v.reshape(-1,3) for v in season]))
    except ValueError as e:
        if "lattice memory gate" not in str(e):raise
        row["status"]="lattice_memory_gate";return row
    AL=[D.Lattice(v,ww,exa) for v,ww in zip(annual,w)]
    SL=[S.seasonal_lattice(v,ww,exs) for v,ww in zip(season,w)]
    O0=S.observed_lattice(season[0],n._month.to_numpy(int),w[0],exs)
    row["raw_annual_TV"]=D.tv(AL[0].p,AL[1].p)
    m1,_,_,_=D.analog(SL[2].p,SL[3].p);m2,_,_,_=D.analog(SL[4].p,SL[5].p)
    sm=m1&m2
    if not sm.any():
        row["status"]="no_common_seasonal_mass";return row
    row["seasonal_analogue_cells"]=int(sm.sum())
    smf=sm.astype(float)
    site=[S.site_adjoint(L,smf,len(f)) for L,f in zip(SL,parts)]
    mass=np.array([ww@v for ww,v in zip(w,site)])
    for name,v in zip(names,mass):row[name+"_seasonal_support_mass"]=float(v)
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
    aa=[L.smooth(v)/m for L,v,m in zip(AL,site,mass)]
    for p in aa:P.check(p.sum(),1.)
    p,q=aa[:2]
    m1,_,_,_=D.analog(aa[2],aa[3]);m2,_,_,_=D.analog(aa[4],aa[5])
    am=m1&m2
    if not am.any():
        row["status"]="no_common_annual_mass";return row
    row["annual_analogue_cells"]=int(am.sum())
    amf=am.astype(float)
    avail=[D.C.adjoint(L,amf) for L in AL]
    joint=np.array([ww@(u*v) for ww,u,v in zip(w,site,avail)])
    for name,v,pp,m in zip(names,joint,aa,mass):
        row[name+"_joint_support_mass"]=float(v);P.check(v,m*float((pp*am).sum()))
    if joint.min()<=EPS:
        row["status"]="no_common_annual_mass";return row
    for j in (0,1,4,5):
        f=parts[j];ef=D.effective(w[j]*site[j]*avail[j]/joint[j],f.user_id.astype(str).to_numpy())
        row[names[j]+"_joint_record_ESS"],row[names[j]+"_joint_observer_ESS"]=map(float,ef)
        if not D.adequate(ef):
            row["status"]="insufficient_joint_ESS";return row
    target=D.normalize(q*am);alpha=float(joint[1])
    assert np.max(alpha*target-AL[1].p)<TOL
    pred=[]
    for j in (2,4):
        pred.extend([D.normalize(aa[j+1]*am),D.transfer(p,aa[j],aa[j+1],am)])
        for density in (SL[0].p,O0.p):
            r=np.divide(density,SL[j].p,out=np.zeros_like(density),where=sm)
            peak=float(r.max())
            if peak<=EPS:
                row["status"]="insufficient_model_mass";return row
            a0=S.site_adjoint(SL[j+1],r/peak,len(parts[j+1]))
            pp=AL[j+1].smooth(a0)*am
            if pp.sum()<=EPS:
                row["status"]="insufficient_model_mass";return row
            pred.append(D.normalize(pp))
    f=float(valid[1]/base[1])
    row.update(status="descriptive",target_retained_global_mass=float(valid[1]*alpha),
        target_retained_context_mass=f*alpha,raw_common_annual_TV=D.tv(D.normalize(p*am),target))
    for name,v in zip(MODELS,pred):
        row[name+"_TV"]=D.tv(v,target)
        lo,hi=P.full_bounds(alpha*v,AL[1].p,alpha)
        row[name+"_complete_full_lower"]=lo;row[name+"_complete_full_upper"]=hi
        row[name+"_original_lower"]=max(0.,f*lo-(1-f))
        row[name+"_original_upper"]=min(1.,f*hi+1-f)
    # Descriptive differences of incremental TV gains, not factorial causal effects.
    for use in USES:
        row["proxy_gain_"+use]=row["area_"+use+"_TV"]-row["proxy_"+use+"_TV"]
    for bg in BACKGROUNDS:
        for use in USES[1:]:
            row[bg+"_gain_"+use+"_vs_opportunity"]=row[bg+"_opportunity_TV"]-row[bg+"_"+use+"_TV"]
        row[bg+"_gain_uniform_vs_annual"]=row[bg+"_annual_TV"]-row[bg+"_uniform_TV"]
        row[bg+"_gain_dated_vs_uniform"]=row[bg+"_uniform_TV"]-row[bg+"_dated_TV"]
    row["uniform_gain_difference_proxy_minus_area"]=row["proxy_gain_uniform_vs_opportunity"]-row["area_gain_uniform_vs_opportunity"]
    P.check(row["uniform_gain_difference_proxy_minus_area"],row["proxy_gain_uniform"]-row["proxy_gain_opportunity"])
    return row

def self_test():
    rng=np.random.default_rng(19);x=rng.normal(size=(240,3));z=np.repeat(x[:,None,:],12,axis=1)
    fs=[]
    for j in range(6):
        f=pd.DataFrame(x,columns=["pc0","pc1","pc2"])
        f["_row"]=np.arange(240);f["_valid"]=True;f["_month"]=np.arange(240)%12;f["_w"]=1./240
        if j in (0,1,4,5):f["user_id"]=[f"{j}-{i}" for i in range(240)]
        fs.append(f)
    r=compare({},fs,z);assert r["status"]=="descriptive",r
    P.check([r[m+"_TV"] for m in MODELS],0.)
    # With equal background measures, both arms of every score contrast must coincide.
    x2=rng.normal(size=(240,3));z=np.vstack([z,np.repeat(x2[:,None,:],12,axis=1)])
    for j in (1,3,5):
        fs[j].loc[:,["pc0","pc1","pc2"]]=x2;fs[j]["_row"]=240+np.arange(240)
    r=compare({},fs,z);assert r["status"]=="descriptive",r
    P.check([r["proxy_gain_"+m] for m in USES],0.)
    P.check(r["uniform_gain_difference_proxy_minus_area"],0.)
    print("PASS 2x4 common-support transport, equality and increment identities",flush=True)

def main():
    self_test();OUT.mkdir(parents=True,exist_ok=False);T.OUT=OUT
    f=A.ROOT/"private/pr293_reference.zip";assert hashlib.sha256(f.read_bytes()).hexdigest()==SHA293
    with ZipFile(f) as z:
        assert z.testzip() is None
        old=pd.read_csv(z.open("summary.csv")).query('background=="full_WCVP"').set_index(["species","weight"])
        assert json.load(z.open("receipt.json"))["source"]==161089
    assert len(old)==4 and old.index.is_unique
    f=A.ROOT/"private/pr297_reference.zip"
    assert hashlib.sha256(f.read_bytes()).hexdigest()==SHA297
    with ZipFile(f) as z:
        assert z.testzip() is None
        prior=pd.read_csv(z.open("scores.csv")).set_index(KEY)
        rec297=json.load(z.open("receipt.json"))
        assert rec297["source"]==161089 and len(prior)==240 and prior.index.is_unique
    prior_scale={r["species"]:r for r in rec297["seasonal_scales"]}
    matched_replay=[]
    eco,es=E.load_ecoregions();assert es["sha256"]==P.SHA_ECO
    auth=A.authority_source((A.ROOT/"private/authority350.zip").read_bytes())
    wild=pd.read_csv(A.ROOT/"private/focal_wild.csv.gz",dtype={"obs_id":str,"user_id":str},low_memory=False)
    assert len(wild)==297622 and wild.obs_id.is_unique and wild.user_id.notna().all()
    wild["_cell"]=A.angular_cells(wild.latitude,wild.longitude)
    ref_ids=wild.sort_values("obs_id").drop_duplicates(["taxon_name","range_state","_cell","user_id"]).obs_id
    assert len(ref_ids)==144178
    land=A.background_mesh(auth)
    eff=pd.read_csv(M.EFF,dtype={"obs_id":str,"user_id":str,"tdwg_level3_code":str},low_memory=False)
    assert eff.obs_id.is_unique and not np.intersect1d(wild.obs_id,eff.obs_id).size
    nw=len(wild)
    allcoords=pd.concat((wild[["latitude","longitude"]],eff[["latitude","longitude"]]),ignore_index=True)
    allcoords,land,_=A.apply_original_five_CHELSA(allcoords,land,source_meta=Path("analysis/v4/environment_source_metadata.json"),work=A.ROOT/"private/rasters")
    wild[list(A.AXES)]=allcoords.iloc[:nw][list(A.AXES)].to_numpy(float)
    eff[list(A.AXES)]=allcoords.iloc[nw:][list(A.AXES)].to_numpy(float)
    del allcoords
    eff=eff.dropna(subset=list(A.AXES)).copy();assert len(eff)==172478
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
        pe=eff.loc[eff.tdwg_level3_code.isin(set(env.TDWG_code.astype(str)))].copy().reset_index(drop=True)
        pe[["pc0","pc1","pc2"]]=((pe[list(A.AXES)].to_numpy(float)-mu)/sd)@V[:3].T/sc
        pe["_row"]=len(g)+len(env)+np.arange(len(pe));pe["_half"]=M.observer_fold(pe)
        xy=pd.concat((g[["latitude","longitude"]],env[["latitude","longitude"]],pe[["latitude","longitude"]]),ignore_index=True)
        valid_coord=np.isfinite(xy.to_numpy(float)).all(1)&xy.latitude.between(-90,90)&xy.longitude.between(-180,180)
        zz=np.full((len(xy),12,3),np.nan)
        zz[valid_coord]=windows(WC.normals(xy.loc[valid_coord],TEMP))
        ok=np.isfinite(zz).all((1,2))
        native_env=env._range.eq("native").to_numpy()&ok[len(g):len(g)+len(env)]
        assert native_env.sum()>=D.MIN_BG
        v=zz[len(g):len(g)+len(env)][native_env];aw=D.normalize(env.loc[native_env,"_area_weight"].to_numpy(float))
        sm=np.einsum("n,nmk->k",aw,v)/12
        ss=np.sqrt(np.einsum("n,nmk->k",aw,(v-sm)**2)/12)
        assert np.isfinite(ss).all() and (ss>EPS).all()
        zz=(zz-sm)/ss
        scales.append(dict(species=sp,axes=list(AXES),mean=sm.tolist(),sd=ss.tolist()))
        P.check(sm,prior_scale[sp]["mean"]);P.check(ss,prior_scale[sp]["sd"])
        for f,area in ((g,False),(env,True),(pe,False)):
            f["ecocode"],f["biocode"],f["eco_status"]=E.assign(f,eco)
            good=ok[f._row.to_numpy(int)]&np.isfinite(f[["pc0","pc1","pc2"]].to_numpy(float)).all(1)
            if "_month" in f:good&=f._month.to_numpy()>=0
            f["_valid"]=good
        src={"joint":(g.iloc[j0],g.iloc[j1]),
             "all_wild":tuple(g.loc[g.range_state.eq(a)] for a in ("native","introduced"))}
        bg=tuple(env.loc[env._range.eq(a)] for a in ("native","introduced"))
        proxy=tuple(pe.loc[pe.tdwg_level3_code.isin(set(f.TDWG_code.astype(str)))] for f in bg)
        for name,frames in list(src.items())+[("area",bg),("proxy",proxy)]:
            for arm,f in zip(("native","introduced"),frames):
                coverage.append(dict(species=sp,cohort=name,arm=arm,records=len(f),complete=int(f._valid.sum()),
                    seasonal_complete=int(ok[f._row.to_numpy(int)].sum()),known_biome=int(f.biocode.ne("UNKNOWN").sum())))
        for cohort,frames in src.items():
            for mode in U.MODES:
                for h in (0,1):
                    a=select(frames[0],1-h,mode);b=select(frames[1],h,mode)
                    assert not np.intersect1d(a.user_id.astype(str),b.user_id.astype(str)).size
                    c,d=[select(f,-1,mode,area=True) for f in bg]
                    u,v=[select(f,1-h,"observer") for f in proxy]
                    for f in (u,v):assert not np.intersect1d(f.user_id.astype(str),b.user_id.astype(str)).size
                    for context in CONTEXTS:
                        meta=dict(species=sp,cohort=cohort,weight=mode,half=h,context=context)
                        frames2=[region(f,context) for f in (a,b,c,d,u,v)]
                        if context=="all" or (sp=="Cirsium vulgare" and context=="B12"):
                            original=S.compare(meta,frames2[:4],zz)
                            refrow=prior.loc[tuple(meta[k] for k in KEY)]
                            assert original["status"]==refrow.status=="descriptive"
                            cols=("raw_annual_TV","target_retained_context_mass")+tuple(name+"_TV" for name in S.MODELS)
                            err=max(abs(float(original[k])-float(refrow[k])) for k in cols)
                            assert err<TOL,(meta,err)
                            matched_replay.append(dict(**meta,absolute_error=err))
                        out.append(compare(meta,frames2,zz))
        print(sp,"seasonal opportunity reconstruction complete",flush=True)
    assert total==161089 and len(out)==240 and len(coverage)==16 and len(replay)==4 and len(matched_replay)==24
    tabs={"scores":pd.DataFrame(out),"coverage":pd.DataFrame(coverage),"replay":pd.DataFrame(replay),"parent_replay":pd.DataFrame(matched_replay)}
    for k,d in tabs.items():
        assert not set(d)&{"obs_id","user_id","latitude","longitude","observed_on","cell_id","_row"}
        d.to_csv(OUT/(k+".csv"),index=False)
    r=dict(status="COMPLETE",source=total,all_wild=len(wild),nonfocal_complete=len(eff),aggregate_only=True,stage_validated=False,
        external_experiment=False,fitness_estimated=False,rows={k:len(v) for k,v in tabs.items()},
        WorldClim_hashes=WC.HASHES,biome_source=es,seasonal_scales=scales,
        max_annual_replay=float(tabs["replay"].absolute_error.max()),max_parent_replay=float(tabs["parent_replay"].absolute_error.max()),
        window="three calendar months before observation; 12 possible windows for spatial prediction")
    (OUT/"receipt.json").write_text(json.dumps(r,indent=2,allow_nan=False)+"\n")
    print(json.dumps(r,indent=2),flush=True)
if __name__=="__main__":
    if "--self-test" in sys.argv:self_test()
    elif "--prepare" in sys.argv:S.prepare()
    else:main()
