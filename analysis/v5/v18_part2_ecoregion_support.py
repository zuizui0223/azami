"""V18 Part II: outcome-blind ecological-region support census.
Reuse authenticated raw source and historical climate novelty. No trait-effect fit,
geographic aggregation, new model selection or record-level output.
"""
import argparse,hashlib,json,subprocess
from pathlib import Path
import numpy as np
import pandas as pd
import geopandas as gpd
import shapely
from shapely.geometry import box
from scipy.spatial import cKDTree
from analysis.v5 import v143_part2_raw_observations as raw
from analysis.v5 import v143_part2_raw_full_sequence as F
from analysis.v5 import phenotype_continuous_enrichment as n
from analysis.v5 import part2_matched_continuous as r

SOURCE="3664cd5d8709ef024a61d720838475915ea3ad25"
URL="https://storage.googleapis.com/teow2016/Ecoregions2017.zip"
EXPECTED={"Cirsium arvense":(45875,40577,30390,10182,5),
          "Cirsium vulgare":(30560,44077,30540,13536,1)}
RMS=.9/np.sqrt(3.);MAXAXIS=1.;LOCAL_KM=100.

def sha(p):
    h=hashlib.sha256()
    with p.open("rb") as f:
        for chunk in iter(lambda:f.read(1<<20),b""):h.update(chunk)
    return h.hexdigest()

def polygon_parts(g):
    if g is None or g.is_empty:return
    if g.geom_type=="Polygon":yield g
    elif g.geom_type in ("MultiPolygon","GeometryCollection"):
        for x in g.geoms:yield from polygon_parts(x)

def assign_points(lonlat,geoms,codes):
    # A point covered by conflicting ecological categories stays ambiguous.
    # Duplicate pieces of the same ecoregion do not create false ambiguity.
    unique,inv=np.unique(lonlat,axis=0,return_inverse=True)
    pts=shapely.points(unique);tree=shapely.STRtree(pts)
    result=np.full(len(unique),-1,dtype=np.int32);amb=np.zeros(len(unique),bool)
    for g,code in zip(geoms,codes,strict=True):
        for part in polygon_parts(g):
            if part.is_empty:continue
            ids=tree.query(part,predicate="covers")
            old=result[ids]
            amb[ids]|=(old>=0)&(old!=code)
            result[ids]=np.where(old<0,code,old)
    result[amb]=-2
    return result[inv]

def selftest():
    p=np.array([[.5,.5],[1.,.5],[2.5,.5],[4.,4.],[.5,.5]])
    z=assign_points(p,[box(0,0,1,1),box(1,0,3,1),box(0,0,1,1)],[0,1,0])
    np.testing.assert_array_equal(z,[0,-2,1,-1,0])
    a=np.array([[0.,0.,0.,0.,0.],[1.02,0,0,0,0],[.7,.7,0,0,0]])
    np.testing.assert_array_equal(climate_supported(a,np.zeros((1,5))),[True,False,True])
    print("PASS point assignment, conflicting-boundary and continuous climate support checks",flush=True)

def load_ecos(path,expected_hash):
    assert sha(path)==expected_hash
    g=gpd.read_file("zip://"+str(path.resolve()))
    assert g.crs is not None
    g=g.to_crs(4326)
    required={"ECO_ID","ECO_NAME","BIOME_NUM","BIOME_NAME","REALM"}
    assert required<=set(g)
    num=pd.to_numeric(g.ECO_ID,errors="coerce")
    bio=pd.to_numeric(g.BIOME_NUM,errors="coerce")
    valid=num.notna()&(num>0)&bio.between(1,14)&g.REALM.notna()
    good=g.loc[valid].copy()
    good["ECO_ID"]=num[valid].astype(int);good["BIOME_NUM"]=bio[valid].astype(int)
    cols=["ECO_ID","BIOME_NUM","REALM"]
    keys=good[cols].drop_duplicates().sort_values(cols).reset_index(drop=True)
    assert 780<=keys.ECO_ID.nunique()<=900 and keys.BIOME_NUM.nunique()==14
    keys["_code"]=np.arange(len(keys))
    code=good[cols].merge(keys,on=cols,how="left",validate="many_to_one")["_code"].to_numpy()
    geoms=good.geometry.to_numpy();bad=~shapely.is_valid(geoms)
    geoms[bad]=shapely.make_valid(geoms[bad])
    audit=dict(url=URL,sha256=expected_hash,bytes=path.stat().st_size,
        original_features=len(g),terrestrial_features=len(good),unique_ecoregion_ids=keys.ECO_ID.nunique(),
        unique_ecoregion_biome_realm_combinations=len(keys),biomes=keys.BIOME_NUM.nunique(),
        realms=keys.REALM.nunique(),excluded_special_or_missing_features=int((~valid).sum()),
        invalid_features_repaired=int(bad.sum()),boundary_policy="covers; conflicting IDs unassigned; no nearest polygon snapping")
    return geoms,code,keys,audit

def climate_supported(a,b):
    a=np.asarray(a,float);b=np.asarray(b,float)
    if len(a)==0 or len(b)==0:return np.zeros(len(a),bool)
    b=np.unique(b,axis=0);tree=cKDTree(b)
    radius=RMS*np.sqrt(5)
    d,j=tree.query(a,k=1)
    out=(d<=radius+1e-12)&(np.max(abs(a-b[j]),axis=1)<=MAXAXIS+1e-12)
    ix=np.flatnonzero((d<=radius+1e-12)&~out)
    for start in range(0,len(ix),128):
        k=ix[start:start+128]
        for i,nb in zip(k,tree.query_ball_point(a[k],radius+1e-12),strict=True):
            if len(nb):out[i]=np.any(np.max(abs(b[nb]-a[i]),axis=1)<=MAXAXIS+1e-12)
    return out

def conditional_support(a,b,xa,xb,column):
    ok=np.zeros(len(a),bool)
    for v in a.loc[a[column].notna(),column].unique():
        i=np.flatnonzero(a[column].eq(v).to_numpy());j=np.flatnonzero(b[column].eq(v).to_numpy())
        ok[i]=climate_supported(xa[i],xb[j])
    return ok

def local_support(f,lab):
    ok=np.zeros(len(f),bool)
    for v in f.loc[f.eco.notna(),"eco"].unique():
        ix=np.flatnonzero(f.eco.eq(v).to_numpy())
        for a,b in ((0,1),(1,0)):
            i=ix[lab[ix]==a];j=ix[lab[ix]==b]
            if len(i) and len(j):
                x=raw.unit(f.iloc[i].latitude.to_numpy(),f.iloc[i].longitude.to_numpy())
                y=raw.unit(f.iloc[j].latitude.to_numpy(),f.iloc[j].longitude.to_numpy())
                d,_=cKDTree(y).query(x)
                ok[i]=d<=raw.chord(LOCAL_KM)+1e-12
    return ok

def summary_count(sp,state,f,eligible,lab,rows):
    for g in ("all","assigned","unassigned","ambiguous"):
        mask={"all":np.ones(len(f),bool),"assigned":f["_eco_code"].ge(0).to_numpy(),
              "unassigned":f["_eco_code"].eq(-1).to_numpy(),"ambiguous":f["_eco_code"].eq(-2).to_numpy()}[g]
        z=f.loc[mask]
        ids=set(z.obs_id);q=eligible.obs_id.isin(ids).to_numpy()
        e=eligible.loc[q]
        rows.append(dict(species=sp,range=state,assignment=g,source_records=len(z),
            climate_complete=int(np.isfinite(z[list(r.AXES)].to_numpy(float)).all(1).sum()),
            joint_records=len(e),observers=e.user_id.nunique(),locations=len(e[["latitude","longitude"]].drop_duplicates()),
            ecoregions=e.eco.nunique(),biomes=e.biome.nunique(),realms=e.realm.nunique(),
            analogue=int((lab[q]==0).sum()) if state=="introduced" else None,
            novel=int((lab[q]==1).sum()) if state=="introduced" else None,
            outside_climate_grid=int((lab[q]==-1).sum()) if state=="introduced" else None))

def groups(sp,state,f,lab,rows):
    for col in ("realm","biome"):
        for name,ix in f.groupby(col,dropna=False,sort=True).indices.items():
            e=f.iloc[ix]
            rows.append(dict(species=sp,range=state,level=col,category=str(name),joint_records=len(e),
                observers=e.user_id.nunique(),locations=len(e[["latitude","longitude"]].drop_duplicates()),
                ecoregions=e.eco.nunique(),
                analogue=int((lab[ix]==0).sum()) if state=="introduced" else None,
                novel=int((lab[ix]==1).sum()) if state=="introduced" else None))
    
def eco_support(sp,sn,si,lab,near,rows):
    for state,f,ll in (("native",sn,np.zeros(len(sn),int)),("introduced",si,lab)):
        g=f.loc[f.eco.notna()].copy()
        # Aggregate number of regions satisfying each observation-count threshold;
        # thresholds are a support census, not model selection or fitting gates.
        n=g.groupby("eco").size()
        for min_n in (1,10,20,50,100):
            rows.append(dict(species=sp,range=state,diagnostic="total_regions",minimum_per_arm=min_n,
                             regions=int((n>=min_n).sum()),records=int(n[n>=min_n].sum())))
        if state=="introduced":
            for tag,k in (("both_novelty_arms",np.ones(len(f),bool)),("both_within_100km",near)):
                a=f.loc[k&(ll==0)&f.eco.notna().to_numpy()].groupby("eco").size()
                b=f.loc[k&(ll==1)&f.eco.notna().to_numpy()].groupby("eco").size()
                tab=pd.concat([a,b],axis=1).fillna(0).to_numpy()
                for min_n in (1,10,20,50,100):
                    sel=np.all(tab>=min_n,axis=1)
                    rows.append(dict(species=sp,range=state,diagnostic=tag,minimum_per_arm=min_n,
                                     regions=int(sel.sum()),records=int(tab[sel].sum())))
    a=sn.groupby("eco").size();b=si.groupby("eco").size()
    tab=pd.concat([a,b],axis=1).fillna(0).to_numpy()
    for min_n in (1,10,20,50,100):
        sel=np.all(tab>=min_n,axis=1)
        rows.append(dict(species=sp,range="both",diagnostic="same_ecoregion_both_ranges",minimum_per_arm=min_n,
                         regions=int(sel.sum()),records=int(tab[sel].sum())))

def main():
    ap=argparse.ArgumentParser();ap.add_argument("--vector",type=Path,required=True);ap.add_argument("--vector-sha",required=True);ap.add_argument("--out",type=Path,required=True)
    args=ap.parse_args()
    assert subprocess.check_output(["git","rev-parse","HEAD"],text=True).strip()==SOURCE
    selftest()
    geoms,code,keys,va=load_ecos(args.vector,args.vector_sha)
    auth=r.authority_source((r.ROOT/"private/authority350.zip").read_bytes())
    wild=pd.read_csv(r.ROOT/"private/focal_wild.csv.gz",dtype={"obs_id":str,"user_id":str},low_memory=False)
    assert len(wild)==297622 and wild.obs_id.is_unique and wild.user_id.notna().all()
    # Historical reference replay only, not phenotype subsampling or a new grid target.
    wild["_cell"]=r.angular_cells(wild.latitude,wild.longitude)
    ref_ids=wild.sort_values("obs_id").drop_duplicates(["taxon_name","range_state","_cell","user_id"]).obs_id
    assert len(ref_ids)==144178
    land=r.background_mesh(auth)
    wild,land,_=r.apply_original_five_CHELSA(wild,land,source_meta=Path("analysis/v4/environment_source_metadata.json"),work=r.ROOT/"private/rasters")
    measured=r.load_three_axis(r.ROOT/"private/original-measured.csv.gz")
    wild=wild.drop(columns=[c for c in measured if c!="obs_id"],errors="ignore").merge(measured,on="obs_id",how="left",validate="one_to_one")
    xy=wild[["longitude","latitude"]].to_numpy(float)
    assert np.isfinite(xy).all() and np.all(abs(xy[:,0])<=180) and np.all(abs(xy[:,1])<=90)
    wild["_eco_code"]=assign_points(xy,geoms,code)
    k=keys.set_index("_code")
    # Internal unique ecological category index is not exported.
    wild["eco"]=wild["_eco_code"].where(wild["_eco_code"]>=0)
    wild["biome"]=wild["_eco_code"].map(k.BIOME_NUM)
    wild["realm"]=wild["_eco_code"].map(k.REALM)
    print("PASS polygon assignment",json.dumps(va),flush=True)
    census=[];strata=[];coverage=[];support=[];context=[]
    for sp,f in wild.groupby("taxon_name",sort=True):
        f=f.sort_values("obs_id",kind="stable")
        cf=f.dropna(subset=list(r.AXES))
        sn0,si0=[cf.loc[cf.range_state==v] for v in r.RANGES]
        rn,ri=[cf.loc[(cf.range_state==v)&cf.obs_id.isin(ref_ids)] for v in r.RANGES]
        env,_=n._background_species_audit(auth,land.dropna(subset=list(n.VARIABLES)),sp,land)
        en=env[env._range=="native"];ei=env[env._range=="introduced"]
        tr,edges,oldnat,oldinv=n._pca_env_2d(en,ei,rn,ri,return_grid=True)
        np.testing.assert_allclose(1-abs(oldnat-oldinv).sum()/2,F.OLD_D[sp],atol=1e-5)
        nat,inv=F.raw_pca(tr,edges,en,ei,sn0,si0)["records"]
        sn,si=[raw.eligible(f.loc[f.range_state==v]) for v in r.RANGES]
        lab=F.labels(si,tr,edges,nat,inv,"core95")
        assert (len(sn),len(si),int((lab==0).sum()),int((lab==1).sum()),int((lab==-1).sum()))==EXPECTED[sp]
        for state,e,ll in (("native",sn,np.zeros(len(sn),int)),("introduced",si,lab)):
            summary_count(sp,state,f[f.range_state==state],e,ll,census)
            groups(sp,state,e,ll,strata)
        near=local_support(si,lab)
        eco_support(sp,sn,si,lab,near,support)
        x=sn[list(r.AXES)].to_numpy(float);y=si[list(r.AXES)].to_numpy(float)
        mu=x.mean(0);sd=x.std(0);assert np.all(sd>0)
        x,y=(x-mu)/sd,(y-mu)/sd
        for state,a,b,xa,xb,ll in (("native",sn,si,x,y,np.zeros(len(sn),int)),("introduced",si,sn,y,x,lab)):
            ok={"any_range_analogue":climate_supported(xa,xb)}
            for col in ("biome","realm","eco"):ok["same_"+col+"_analogue"]=conditional_support(a,b,xa,xb,col)
            for label,keep in (("all",np.ones(len(a),bool)),("analogous",ll==0),("novel",ll==1)):
                if state=="native" and label!="all":continue
                for name,v in ok.items():
                    coverage.append(dict(species=sp,range=state,climate_group=label,comparison=name,
                         eligible_records=int(keep.sum()),supported_records=int((v&keep).sum()),
                         supported_ecoregions=a.loc[v&keep,"eco"].nunique(),supported_observers=a.loc[v&keep,"user_id"].nunique()))
        for col in ("biome","realm","eco"):
            known=si[col].notna().to_numpy()
            familiar=si[col].isin(sn[col].dropna().unique()).to_numpy()
            for cat,mask in (("sampled_native_context",known&familiar),("not_sampled_native_context",known&~familiar),("unassigned",~known)):
                for label,k0 in (("analogous",lab==0),("novel",lab==1),("outside_grid",lab==-1)):
                    context.append(dict(species=sp,level=col,context=cat,climate_group=label,records=int((mask&k0).sum())))
        for label in (0,1):
            coverage.append(dict(species=sp,range="introduced",climate_group=("analogous" if label==0 else "novel"),
                    comparison="opposite_class_same_ecoregion_100km",eligible_records=int((lab==label).sum()),
                    supported_records=int((near&(lab==label)).sum()),
                    supported_ecoregions=si.loc[near&(lab==label),"eco"].nunique(),
                    supported_observers=si.loc[near&(lab==label),"user_id"].nunique()))
        print("PASS exact raw cohort and ecological support",sp,len(sn),len(si),flush=True)
    args.out.mkdir(parents=True,exist_ok=True)
    for name,rows in (("census",census),("realm_biome_counts",strata),("climate_support",coverage),("ecoregion_support",support),("context_novelty",context)):
        d=pd.DataFrame(rows)
        assert not set(d)&{"obs_id","user_id","latitude","longitude","eco","ECO_ID"}
        d.to_csv(args.out/(name+".csv"),index=False)
        print(name.upper()+"_BEGIN\n"+d.to_csv(index=False)+name.upper()+"_END",flush=True)
    (args.out/"receipt.json").write_text(json.dumps(dict(source=SOURCE,vector=va,
        historical_cohorts_replayed=True,raw_observation_level=True,geographic_grid_for_old_reference_replay_only=True,
        no_new_trait_effect_fit=True,climate_caliper_rms=RMS,climate_max_axis=MAXAXIS,
        climate_scale="species raw native joint cohort",local_radius_km=LOCAL_KM,
        support_existence_not_independent_replicates=True,no_raw_exports=True),indent=2)+"\n")
if __name__=="__main__":main()
