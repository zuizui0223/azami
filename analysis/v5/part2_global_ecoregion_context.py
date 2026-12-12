"""Global ecology-region context; exact PR273 weights and no regional eligibility filter."""
import hashlib,json,sys
from pathlib import Path
from zipfile import ZipFile
import numpy as np
import pandas as pd
from analysis.v5 import part2_global_bio4_direct_inference as I
B,J,A,C,G,D,T,R,F,N=I.B,I.J,I.A,I.C,I.G,I.D,I.T,I.R,I.F,I.N
BASE,SHA,KEY,TOL=I.BASE,I.SHA,I.KEY,I.TOL
OUT=A.ROOT/"part2_global_ecoregion_context"
URL="https://storage.googleapis.com/teow2016/Ecoregions2017.zip"
UNKNOWN="UNKNOWN"
OTHER="POOLED_SMALL_OR_UNKNOWN"
AX=I.AX
BIO=I.BIO
EPS=1e-12

def load_ecoregions():
    import requests,geopandas as gpd,shapely
    folder=A.ROOT/"temp"/"resolve2017"
    folder.mkdir(parents=True,exist_ok=True)
    archive=folder/"Ecoregions2017.zip"
    h=hashlib.sha256();n=0
    with requests.get(URL,stream=True,timeout=(25,150)) as response:
        response.raise_for_status()
        with archive.open("wb") as f:
            for chunk in response.iter_content(1024*1024):
                n+=len(chunk);assert n<700_000_000
                h.update(chunk);f.write(chunk)
    with ZipFile(archive) as z:
        assert z.testzip() is None
        files=[x for x in z.namelist() if Path(x).suffix.lower()==".shp"]
        assert len(files)==1
        stem=Path(files[0]).stem
        for p in z.namelist():
            path=Path(p)
            if path.stem==stem and path.suffix.lower() in (".shp",".shx",".dbf",".prj",".cpg"):
                with (folder/path.name).open("wb") as f:
                    import shutil
                    with z.open(p) as src:shutil.copyfileobj(src,f)
    g=gpd.read_file(folder/(stem+".shp"))
    fields=list(g.columns);print("RESOLVE source fields",fields,flush=True)
    assert g.crs is not None and {"ECO_ID","BIOME_NUM","ECO_NAME","REALM"}<=set(g.columns)
    source_crs=str(g.crs)
    g=g.to_crs(4326)
    bi=pd.to_numeric(g.BIOME_NUM,errors="coerce")
    eco=pd.to_numeric(g.ECO_ID,errors="coerce")
    use=bi.between(1,14)&eco.notna()&(eco>0)
    q=g.loc[use].copy().reset_index(drop=True)
    q["ecocode"]="E"+pd.to_numeric(q.ECO_ID).astype(int).astype(str)
    q["biocode"]="B"+pd.to_numeric(q.BIOME_NUM).astype(int).astype(str)
    assert q.ecocode.nunique()==846 and q.biocode.nunique()==14 and q.REALM.nunique()==8
    assert q.groupby("ecocode").biocode.nunique().max()==1
    bad=~q.geometry.is_valid
    invalid=int(bad.sum())
    q.loc[bad,"geometry"]=q.loc[bad,"geometry"].make_valid()
    assert q.geometry.notna().all() and (~q.geometry.is_empty).all() and q.geometry.is_valid.all()
    limits=q.total_bounds
    assert limits[0]<-170 and limits[2]>170 and limits[1]<-50 and limits[3]>65
    return q,dict(url=URL,bytes=n,sha256=h.hexdigest(),fields=fields,terrestrial_ids=846,
                  biomes=14,realms=8,features=len(q),all_features=len(g),repaired_geometries=invalid,
                  original_crs=source_crs,output_crs=str(g.crs),bounds=limits.tolist())

def assign(frame,q):
    import shapely
    xy=shapely.points(frame.longitude.to_numpy(float),frame.latitude.to_numpy(float))
    idx=shapely.STRtree(q.geometry.to_numpy()).query(xy,predicate="intersects")
    eco=np.full(len(frame),UNKNOWN,object);bi=eco.copy()
    status=np.full(len(frame),"unmatched",object)
    if idx.shape[1]:
        hits=pd.DataFrame(dict(row=idx[0],ecocode=q.ecocode.to_numpy()[idx[1]],
                               biocode=q.biocode.to_numpy()[idx[1]])).drop_duplicates()
        counts=hits.groupby("row").ecocode.transform("nunique")
        one=hits[counts==1].drop_duplicates("row")
        rows=one.row.to_numpy(int)
        eco[rows]=one.ecocode.to_numpy();bi[rows]=one.biocode.to_numpy();status[rows]="unique"
        status[hits.loc[counts>1,"row"].unique()]="ambiguous"
    return eco.astype(str),bi.astype(str),status

def prior_tables():
    assert hashlib.sha256(I.PREV.read_bytes()).hexdigest()==I.PREV_SHA
    with ZipFile(I.PREV) as z:
        assert z.testzip() is None
        out={name:pd.read_csv(z.open(name+".csv"),dtype={"region":str,"continent":str})
             for name in ("thresholds","strata","partial")}
    for k,d in out.items():
        d=d[(d.comparison=="introduced_vs_native")&(d.scenario=="full")]
        cols=KEY+["adjustment"]+({"strata":["trait","level","climate"],"partial":["arm","trait","level"]}.get(k,[]))
        assert not d.duplicated(cols).any()
        out[k]=d.set_index(cols)
    return out

def cov_partition(x,y,w,group):
    g=np.unique(group,return_inverse=True)[1];m=np.bincount(g,weights=w)
    xx=x-w@x;yy=y-w@y
    def mean(v):
        return np.divide(np.bincount(g,weights=w*v),m,out=np.zeros_like(m),where=m>0)
    mx,my=mean(xx),mean(yy)
    vc=float(w@(xx*xx));vt=float(w@(xx*yy))
    bc=float(m@(mx*mx));bt=float(m@(mx*my))
    wc=float(w@((xx-mx[g])**2));wt=float(w@((xx-mx[g])*(yy-my[g])))
    np.testing.assert_allclose([bc+wc,bt+wt],[vc,vt],atol=TOL)
    return dict(variance_total=vc,variance_between=bc,variance_within=wc,
        covariance_total=vt,covariance_between=bt,covariance_within=wt,
        total_slope=vt/vc if vc>EPS else np.nan,between_contribution=bt/vc if vc>EPS else np.nan,
        within_contribution=wt/vc if vc>EPS else np.nan,within_slope=wt/wc if wc>EPS else np.nan)

def pool_labels(labels,users,weights):
    # Common pooling rule: if an arm has 1–9 positive-weight observers, pool that cell in both arms.
    small={UNKNOWN}
    for g,u,w in zip(labels,users,weights):
        for k in np.unique(g):
            n=len(np.unique(u[(g==k)&(w>0)]))
            if 0<n<10:small.add(k)
    return [np.where(np.isin(g,list(small)),OTHER,g) for g in labels]

def analyze(L0,L1,x0,x1,y0,y1,u0,u1,r10,r11,r30,r31,B0,B1,cut,meta,out,frame0,frame1,prior):
    _,_,f0,f1=D.analog(B0,B1)
    frames=(frame0,frame1);users=(u0,u1)
    for adj,fs in (("raw",(np.ones(L0.shape),np.ones(L1.shape))),("common_availability",(f0,f1))):
        a,b=[B.full_arm(L,f,x,y,cut,rr,reg) for L,f,x,y,rr,reg in zip((L0,L1),fs,(x0,x1),(y0,y1),(r10,r11),(r30,r31))]
        arms=(a,b);wts=[r["w"] for r in arms];key=dict(**meta,adjustment=adj)
        oldkey=tuple(key[k] for k in KEY+["adjustment"])
        threshold=B.P.quantile(a["x"],a["w"])
        np.testing.assert_allclose(threshold,prior["thresholds"].loc[oldkey,["q05","q50","q95"]].to_numpy(float),atol=TOL)
        bands=[B.climate_labels(r["x"],threshold) for r in arms]
        # Exact old global joint masses, prior to geographic grouping.
        err=0.
        for arm,r,labs in zip(("reference","target"),arms,bands):
            for j,t in enumerate(B.TRAITS):
                for k,l in enumerate(B.LEVELS):
                    for c,climate in enumerate(B.CLIMATES):
                        joint=float(r["w"][(labs==c)&(r["labels"][:,j]==k)].sum())
                        old=prior["strata"].loc[oldkey+(t,l,climate),arm+"_joint_mass"]
                        err=max(err,abs(joint-float(old)))
        assert err<TOL
        for arm,r,frame,u in zip(("reference","target"),arms,frames,users):
            k=dict(**key,arm=arm)
            w=r["w"];x=r["x"];Z=np.column_stack((np.ones(len(w)),np.delete(r["all_x"],BIO,axis=1)))
            root=np.sqrt(w);X=np.column_stack([x]+[v[2] for v in B.endpoints(r)])
            res=X-Z@np.linalg.lstsq(Z*root[:,None],X*root[:,None],rcond=None)[0]
            for j,(trait,level,y) in enumerate(B.endpoints(r)):
                for scale,col in (("ecoregion","ecocode"),("biome","biocode")):
                    group=frame[col].to_numpy(str)
                    for model,xx,yy in (("marginal",x,y),("partial_FWL",res[:,0],res[:,j+1])):
                        row=cov_partition(xx,yy,w,group)
                        if model=="partial_FWL":
                            old=prior["partial"].loc[oldkey+(arm,trait,level),"chelsa_bio04"]
                            err=max(err,abs(row["total_slope"]-float(old)));assert err<TOL
                        out["partition"].append(dict(**k,trait=trait,level=level,group_scale=scale,model=model,**row))
            for s in ("unique","unmatched","ambiguous"):
                sel=frame.eco_status.to_numpy(str)==s
                out["coverage"].append(dict(**k,status=s,records=int(sel.sum()),mass=float(w[sel].sum())))
            # Retain all observations, only pool small geographic labels in the export.
        for scale,col in (("ecoregion","ecocode"),("biome","biocode")):
            groups=pool_labels([f[col].to_numpy(str) for f in frames],users,wts)
            for arm,r,g,labs in zip(("reference","target"),arms,groups,bands):
                w=r["w"];levels=np.unique(g)
                for name in levels:
                    sel=g==name;mass=float(w[sel].sum())
                    if mass<=0:continue
                    out["group_mass"].append(dict(**key,arm=arm,group_scale=scale,group=name,
                        mass=mass,low_bio4_joint=float(w[sel&(labs==0)].sum()),
                        high_bio4_joint=float(w[sel&(labs==2)].sum())))
                    for trait,level,y in B.endpoints(r):
                        joint=float(w[sel]@y[sel])
                        out["group_trait"].append(dict(**key,arm=arm,group_scale=scale,group=name,
                            trait=trait,level=level,mass=mass,joint=joint,conditional=joint/mass))
                np.testing.assert_allclose(sum(w[g==name].sum() for name in levels),1,atol=TOL)
        # Shared support of biome x fixed BIO4 bands, without requiring common ecoregion IDs.
        labels=[np.char.add(np.char.add(f.biocode.to_numpy(str),":"),np.asarray(l,dtype=str)) for f,l in zip(frames,bands)]
        pooled=pool_labels(labels,users,wts)
        # Unknown / sparse cell is not a matched ecological context. Keep in full mass, exclude from matched transport.
        pooled=[np.where(np.char.startswith(g,"UNKNOWN:"),OTHER,g) for g in pooled]
        lev=np.unique(np.concatenate(pooled));n=len(lev)
        gs=[np.searchsorted(lev,g) for g in pooled]
        p,q=[np.bincount(g,weights=w,minlength=n) for g,w in zip(gs,wts)]
        shared=np.minimum(p,q);ok=(p>0)&(lev!=OTHER)
        shared[lev==OTHER]=0;alpha=float(shared.sum())
        for j,t in enumerate(B.TRAITS):
            for k,l in enumerate(B.LEVELS):
                joints=[np.bincount(g,weights=w*(r["labels"][:,j]==k),minlength=n) for r,g,w in zip(arms,gs,wts)]
                hn,hi=[np.divide(v,m,out=np.zeros_like(m),where=m>0) for v,m in zip(joints,(p,q))]
                pred=float(q[ok]@hn[ok]);missing=float(q[~ok].sum());actual=float(joints[1].sum())
                observed=float(joints[1].sum()-joints[0].sum())
                delta=float(shared@(hi-hn))
                for z,name in enumerate(lev):
                    out["biome_band"].append(dict(**key,trait=t,level=l,context=name,
                        reference_mass=p[z],target_mass=q[z],reference_joint=joints[0][z],target_joint=joints[1][z],
                        common_mass=shared[z],shared_frequency_component=shared[z]*(hi[z]-hn[z])))
                out["biome_transport"].append(dict(**key,trait=t,level=l,observed_change=observed,
                    actual_target=actual,predicted_lower=pred,predicted_upper=pred+missing,
                    residual_lower=actual-pred-missing,residual_upper=actual-pred,
                    supported_target_mass=1-missing,shared_mass=alpha,shared_component=delta,
                    shared_conditional_delta=delta/alpha if alpha>EPS else np.nan))
        out["replay"].append(dict(**key,max_abs_error=err))

def self_test():
    import geopandas as gpd
    from shapely.geometry import box
    q=gpd.GeoDataFrame({"ecocode":["E1","E2"],"biocode":["B1","B2"]},
        geometry=[box(0,0,1,1),box(1,0,2,1)],crs=4326)
    f=pd.DataFrame({"longitude":[.5,1,3],"latitude":[.5,.5,.5]})
    assert assign(f,q)[2].tolist()==["unique","ambiguous","unmatched"]
    x=np.array([0.,1.,3.,4.]);w=np.ones(4)/4;y=x*2
    d=cov_partition(x,y,w,np.array(["a","a","b","b"]))
    np.testing.assert_allclose([d["total_slope"],d["within_slope"]],[2,2],atol=TOL)
    p=pool_labels([np.array(["a"]*10+["b"]),np.array(["a"]*10+["b"]*10)],
                  [np.arange(11),np.arange(20)],[np.ones(11),np.ones(20)])
    assert p[0][-1]==p[1][-1]==OTHER
    print("PASS unique/ambiguous spatial assignment, exact covariance and common sparse pooling",flush=True)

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
    prior=prior_tables()
    eco,source=load_ecoregions()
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
    total=0;out={k:[] for k in ("partition","coverage","group_mass","group_trait","biome_band","biome_transport","replay")};replays=[]
    for sp,g in wild.groupby("taxon_name",sort=True):
        env,_=N._background_species_audit(auth,land.dropna(subset=list(N.VARIABLES)),sp,land)
        sn,si,_,x,t=T.cohort(sp,g.sort_values("obs_id",kind="stable"),env,ref_ids)
        assert (len(sn),len(si))=={"Cirsium arvense":(45875,40577),"Cirsium vulgare":(30560,44077)}[sp]
        sn,si=sn.copy(),si.copy()
        for f in (sn,si):
            f["ecocode"],f["biocode"],f["eco_status"]=assign(f,eco)
            print(sp,f.range_state.iloc[0],f.eco_status.value_counts().to_dict(),flush=True)
        total+=len(sn)+len(si)
        I.species(sp,sn,si,x,t,env,g,ref,out,replays,prior)
    assert total==161089 and len(replays)==8 and len(out["replay"])==16
    tabs={k:pd.DataFrame(v) for k,v in out.items()};tabs["D1_replay"]=pd.DataFrame(replays)
    assert len(tabs["partition"])==1536 and len(tabs["biome_transport"])==144
    for k,d in tabs.items():
        assert not set(d)&{"obs_id","user_id","latitude","longitude","observed_on"}
        d.to_csv(OUT/(k+".csv"),index=False)
    receipt=dict(status="COMPLETE_ECOREGION_CONTEXT",source=total,rows={k:len(v) for k,v in tabs.items()},
                 source_receipt=source,max_replay=float(tabs["replay"].max_abs_error.max()),
                 aggregate_only=True,no_regional_eligibility_filter=True,competition_measured=False)
    (OUT/"receipt.json").write_text(json.dumps(receipt,indent=2,allow_nan=False)+"\n")
    print(json.dumps(receipt,indent=2),flush=True)

if __name__=="__main__":
    if "--self-test" in sys.argv:self_test()
    else:main()
