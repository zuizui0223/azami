"""Direct three-arm environmental standardization of observed CV categories."""
import hashlib,json,sys,shutil
from pathlib import Path
from zipfile import ZipFile
import numpy as np
from analysis.v5.jtnm_runner_integration import folds_from_frames
from analysis.v5.jtnm_variance_factors import contexts
from analysis.v5.jtnm_observer_balance import Session
import pandas as pd
from scipy.spatial import cKDTree
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components
from analysis.v5 import part2_soil_habitat_native_calibration as K
J,E,I,B,A,D,T,N,F,S=K.J,K.E,K.I,K.B,K.A,K.D,K.T,K.N,K.F,K.S
BASE,SHA,KEY,TOL,ECO_SHA,EPS=K.BASE,K.SHA,K.KEY,K.TOL,K.ECO_SHA,K.EPS
OUT=A.ROOT/"part2_regional_environment_standardization"
COMP_SHA="aea6114ca69da19ad1006869e257ccb50f8439c3a0f32d2a7672b57afd3897f5"
COMP_REF=None
EARTH=6371.0088
ARM=("N001","I001","I002")
CONTEXTS=("biome_bio4","soil_habitat_3x3","soil_habitat_9x9","soil_habitat_3x3_pc3")
PANELS=("all_years","2018_2021","2022_2025")

def occupied_components(lat,lon,distance):
    assert len(lat)==len(lon) and len(lat)>0
    assert np.isfinite(lat).all() and np.isfinite(lon).all()
    assert (abs(lat)<=90).all() and (abs(lon)<=180).all()
    row=np.minimum(np.floor((lat+90)*2).astype(int),359)
    col=np.floor(((lon+180)%360)*2).astype(int)
    cells,inv=np.unique(np.column_stack((row,col)),axis=0,return_inverse=True)
    y=np.deg2rad((cells[:,0]+.5)/2-90)
    x=np.deg2rad((cells[:,1]+.5)/2-180)
    xyz=np.column_stack((np.cos(y)*np.cos(x),np.cos(y)*np.sin(x),np.sin(y)))
    pairs=cKDTree(xyz).query_pairs(2*np.sin(distance/(2*EARTH)),output_type="ndarray")
    n=len(cells)
    graph=coo_matrix((np.ones(len(pairs),dtype=np.int8),(pairs[:,0],pairs[:,1])),shape=(n,n)).tocsr()
    k,lab=connected_components(graph,directed=False)
    size=np.bincount(lab[inv],minlength=k)
    order=np.lexsort((np.arange(k),-size))
    ids=np.empty(k,int);ids[order]=np.arange(k)
    result=ids[lab[inv]]
    assert len(result)==len(lat) and len(np.unique(result))==k
    return result, inv



def load_component_reference():
    global COMP_REF
    p=A.ROOT/"private/pr309_component_reference.zip"
    assert hashlib.sha256(p.read_bytes()).hexdigest()==COMP_SHA
    with ZipFile(p) as z:
        assert z.testzip() is None
        COMP_REF=pd.read_csv(z.open("component_replay.csv")).set_index("component")
    assert COMP_REF.index.is_unique and COMP_REF.species.eq("Cirsium vulgare").all()
    assert tuple(int(COMP_REF.loc[v,"records"]) for v in ARM)==(30552,35982,3733)

def assign_components(f,prefix,out):
    lab,_=occupied_components(f.latitude.to_numpy(float),f.longitude.to_numpy(float),500)
    labels=np.array([prefix+f"{i+1:03d}" for i in lab])
    seen=set()
    for v in np.unique(labels):
        g=f.loc[labels==v];n=len(g);u=g.user_id.nunique()
        if n>=100 and u>=20:
            x=COMP_REF.loc[v];assert (n,u)==(int(x.records),int(x.observers));seen.add(v)
        out["component_replay"].append(dict(component=v,records=n,observers=u,prior_supported=v in seen))
    assert seen==set(v for v in COMP_REF.index if v.startswith(prefix))
    return labels

def combine(*args):
    x=np.asarray(args[0],str)
    for y in args[1:]:x=F.combine(x,np.asarray(y,str))
    return x

def pc_bins(arms):
    x=arms[0]["all_x"]
    mu=x.mean(0);_,_,v=np.linalg.svd(x-mu,full_matrices=False)
    p=[(a["all_x"]-mu)@v[:3].T for a in arms]
    sd=p[0].std(0);assert np.isfinite(sd).all() and (sd>EPS).all()
    return [np.array(["pc"+",".join(map(str,r)) for r in np.floor(z/sd+.5).astype(int)]) for z in p]

def summarize(meta,groups,out):
    row=dict(**meta,status="empty_arm")
    if min(len(g["w"]) for g in groups)==0:
        out["scores"].append(row);return
    levels=np.unique(np.concatenate([g["cell"] for g in groups]))
    P=[];Q=[];Nobs=[];X=[]
    for g in groups:
        i=np.searchsorted(levels,g["cell"]);w=g["w"]
        p=np.bincount(i,weights=w,minlength=len(levels))
        q=np.column_stack([np.bincount(i,weights=w*(g["y"]==j),minlength=len(levels)) for j in range(3)])
        x=np.column_stack([np.bincount(i,weights=w*g["x"][:,j],minlength=len(levels)) for j in range(5)])
        u=pd.DataFrame(dict(i=i,u=g["u"])).drop_duplicates().groupby("i").size().reindex(range(len(levels)),fill_value=0).to_numpy()
        np.testing.assert_allclose(q.sum(1),p,atol=TOL);assert abs(p.sum()-1)<TOL
        P.append(p);Q.append(q);Nobs.append(u);X.append(x)
    ok=np.logical_and.reduce([n>=10 for n in Nobs])&np.array(["UNKNOWN" not in v for v in levels])
    shared=np.minimum.reduce(P)*ok;alpha=float(shared.sum())
    row.update(status="no_common_support",shared_mass=alpha,eligible_cells=int(ok.sum()),total_cells=len(levels))
    for label,p,q,n,g in zip(ARM,P,Q,Nobs,groups):
        row.update({label+"_records":len(g["w"]),label+"_retained":float(p[ok].sum())})
        for j in range(3):row[label+f"_unconditional_{j}"]=float(q[:,j].sum())
    for k,c in enumerate(levels):
        cr=dict(**meta,cell=c,supported=bool(ok[k]),shared_mass=float(shared[k]))
        for label,p,q,n in zip(ARM,P,Q,Nobs):
            cr.update({label+"_mass":p[k],label+"_observers":int(n[k])})
            cr.update({label+f"_joint_{j}":q[k,j] for j in range(3)})
        out["cells"].append(cr)
    if alpha<=EPS:out["scores"].append(row);return
    w=shared[ok]/alpha
    cond=[q[ok]/p[ok,None] for q,p in zip(Q,P)]
    mean=[w@q for q in cond];climate=[w@(x[ok]/p[ok,None]) for x,p in zip(X,P)]
    row["status"]="descriptive"
    for label,p,q,m in zip(ARM,P,Q,mean):
        for j in range(3):
            row[label+f"_supported_{j}"]=float(q[ok,j].sum()/p[ok].sum())
            row[label+f"_standardized_{j}"]=float(m[j])
    for a,b in ((1,0),(2,0),(1,2)):
        k=ARM[a]+"_minus_"+ARM[b];d=mean[a]-mean[b]
        row[k+"_marginal_TV"]=float(.5*np.abs(d).sum())
        row[k+"_conditional_TV"]=float(w@(.5*np.abs(cond[a]-cond[b]).sum(1)))
        assert row[k+"_marginal_TV"]<=row[k+"_conditional_TV"]+TOL
        for j in range(3):row[k+f"_difference_{j}"]=float(d[j])
        for j in range(5):row[k+f"_climate_axis_{j}"]=float(climate[a][j]-climate[b][j])
    out["scores"].append(row)

def standardize(meta,arms,frames,users,bio,out,cut):
    weights=[a["w"] for a in arms];u=[np.asarray(v,str) for v in users]
    comp=[f.component.to_numpy(str) for f in frames]
    yr=[pd.to_datetime(f.observed_on,format="mixed",errors="coerce",utc=True).dt.year.to_numpy(float) for f in frames]
    base=[combine(f.biocode.to_numpy(str),b) for f,b in zip(frames,bio)]
    soil=[f.soil_class.to_numpy(str) for f in frames];h3=[f.habitat_3x3.to_numpy(str) for f in frames];h9=[f.habitat_9x9.to_numpy(str) for f in frames]
    pc=pc_bins(arms)
    actual_users,global_folds=folds_from_frames(frames,users,B.S.M.fold)
    parts=contexts(frames,arms)
    ctx=(base,[combine(a,b,c) for a,b,c in zip(base,soil,h3)],[combine(a,b,c) for a,b,c in zip(base,soil,h9)],
         [combine(a,b,c,d) for a,b,c,d in zip(base,soil,h3,pc)])
    for panel in PANELS:
        out["_jtnm_session"].add310(dict(meta,panel=panel),pc,weights,[a["y"] for a in arms],[a["labels"] for a in arms],actual_users,global_folds,comp,yr,cut,parts,[a["all_x"] for a in arms])
        ym=[np.ones(len(y),bool) if panel=="all_years" else (y>=2018)&(y<=2021) if panel=="2018_2021" else (y>=2022)&(y<=2025) for y in yr]
        ids=(0,1,1);masks=[(comp[i]==v)&ym[i]&(weights[i]>0) for i,v in zip(ids,ARM)]
        for context,c in zip(CONTEXTS,ctx):
            for j,t in enumerate(B.TRAITS):
                groups=[]
                for i,m in zip(ids,masks):
                    w=weights[i][m];s=w.sum()
                    groups.append(dict(cell=c[i][m],w=w/s if s>0 else w,u=u[i][m],y=arms[i]["labels"][m,j],x=arms[i]["all_x"][m]))
                summarize(dict(**meta,panel=panel,context=context,outcome=t),groups,out)

def replay_and_standardize(key,arms,frames,users,bio,out,cut):
    temp={k:[] for k in ("cell","scores","coverage")}
    J.compute(key,arms,frames,users,bio,"habitat_3x3","all_years",temp)
    assert len(temp["scores"])==8
    for row in temp["scores"]:
        old=K.PRIOR.loc[tuple(row[k] for k in KEY+["adjustment","outcome","parent"])]
        err=0.;n=0
        assert row["status"]==old.status
        for k,v in row.items():
            if k not in old.index or k in ("panel","status"):continue
            if isinstance(v,(int,float,np.number)):
                x=float(old[k]);assert np.isfinite(x)==np.isfinite(v)
                if np.isfinite(x):err=max(err,abs(float(v)-x));n+=1
        assert err<TOL and n>90,(err,n)
        out["joint_replay"].append(dict(**key,outcome=row["outcome"],parent=row["parent"],numeric_checks=n,max_error=err))
    if key['species']=='Cirsium vulgare':standardize(key,arms,frames,users,bio,out,cut)


def infer_with_jtnm(L0,L1,x0,x1,y0,y1,u0,u1,r10,r11,r30,r31,B0,B1,cut,meta,out,frame0,frame1,prior):
    # Original K.analyze owns all legacy gates and weights. Thread its unchanged
    # native cutpoints through the existing callback, then restore that callback.
    previous=K.replay_and_calibrate
    def callback(key,arms,frames,users,bio,result):
        return replay_and_standardize(key,arms,frames,users,bio,result,cut)
    K.replay_and_calibrate=callback
    try:
        return K.analyze(L0,L1,x0,x1,y0,y1,u0,u1,r10,r11,r30,r31,B0,B1,cut,meta,out,frame0,frame1,prior)
    finally:
        K.replay_and_calibrate=previous


def self_test():
    J.self_test()
    n=30;u=np.array([str(i) for i in range(n)])
    c=np.repeat(["a","b"],15)
    y=np.repeat([0,2],15)
    g=[dict(cell=c,w=np.full(n,1/n),u=u,y=y,x=np.ones((n,5))) for _ in range(3)]
    out={"cells":[],"scores":[]};summarize({},g,out)
    assert abs(out["scores"][0]["shared_mass"]-1)<TOL and out["scores"][0]["I001_minus_I002_marginal_TV"]<TOL
    g[1]=dict(g[1],y=np.full(n,2));g[2]=dict(g[2],y=np.full(n,0));summarize({},g,out)
    assert abs(out["scores"][-1]["I001_minus_I002_difference_2"]-1)<TOL
    g[2]=dict(g[2],cell=np.repeat("UNKNOWN",n));summarize({},g,out)
    assert out["scores"][-1]["status"]=="no_common_support"
    lab,_=occupied_components(np.array([0.,.1,40.]),np.array([0.,.1,40.]),500)
    np.testing.assert_array_equal(lab,[0,0,1])
    print("PASS shared three-arm support and known reversal",flush=True)

def main():
    jtnm=Session.from_env("pr310")
    self_test();K.load_prior();load_component_reference()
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
    I.infer=infer_with_jtnm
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
    total=0;out={k:[] for k in ("component_replay","cells","scores","replay","joint_replay","eco_coverage")};replays=[]
    out["_jtnm_session"]=jtnm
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
            for f,prefix in ((sn,'N'),(si,'I')):f['component']=assign_components(f,prefix,out)
        total+=len(sn)+len(si)
        I.species(sp,sn,si,x,t,env,g,ref,out,replays,prior)
    assert total==161089 and len(replays)==8 and len(out["replay"])==16
    assert len(out["scores"])==288 and len(out["joint_replay"])==128
    del out["_jtnm_session"]
    tabs={k:pd.DataFrame(v) for k,v in out.items()};tabs["D1_replay"]=pd.DataFrame(replays)
    for k,d in tabs.items():
        assert len(d)>0,(k,"EMPTY_OUTPUT")
        assert not set(d)&{"obs_id","user_id","latitude","longitude","observed_on"}
        d.to_csv(OUT/(k+".csv"),index=False)
    receipt=dict(status="COMPLETE_CV_REGIONAL_STANDARDIZATION",source=total,rows={k:len(v) for k,v in tabs.items()},
        source_receipt=source,lc100_receipt=lc,soil_receipt=soil_receipt,max_replay=float(tabs["replay"].max_abs_error.max()),
        aggregate_only=True,no_regional_eligibility_filter=True,competition_measured=False,edge_field_validated=False,area_opportunity_tested=False,three_arm_standardization=True,prior_joint_sha256=K.PRIOR_SHA,prior_component_sha256=COMP_SHA)
    (OUT/"receipt.json").write_text(json.dumps(receipt,indent=2,allow_nan=False)+"\n")
    jtnm.finish(OUT)
    print(json.dumps(receipt,indent=2),flush=True)

if __name__=="__main__":
    if "--self-test" in sys.argv:self_test()
    elif "--prepare" in sys.argv:S.prepare();J.soil_prepared();F.prepare()
    else:main()
