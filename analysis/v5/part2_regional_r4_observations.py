"""Observation-level regional R4: no one-per-cell or cell-median response.
Replay climate grids independently of phenotype, classify each observation.
Two local arms within a destination/block, all eligible near opposite arm.
Aggregate outputs only; neither fitting nor ancestry/fitness identified.
"""
import json,sys
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
from scipy.special import ndtr
from analysis.v5 import part2_regional_niche_prepare as G
from analysis.v5 import part2_natural_control_audit as C
from analysis.v5 import part2_probability_pilot as P0
from analysis.v5 import v143_part2_raw_full_sequence as F
R,E,A=C.R,C.E,C.A
ROOT,EXPECTED,VARIABLES,T=G.ROOT,G.EXPECTED,G.VARIABLES,G.T
authority_source,angular_cells,background_mesh=G.authority_source,G.angular_cells,G.background_mesh
apply_original_five_CHELSA,make_cells,make_joint_cells=G.apply_original_five_CHELSA,G.make_cells,G.make_joint_cells
_background_species_audit,_pca_env_2d,_probability_content=G._background_species_audit,G._pca_env_2d,G._probability_content
SEED,REGIONS,keys,occurrences,distance_mask,add=G.SEED,G.REGIONS,G.keys,G.occurrences,G.distance_mask,G.add
OUT=ROOT/"part2_regional_r4_observations"
PRIVATE=ROOT/"private/regional_r4_observations"
CATEGORIES=("unoccupied","abandonment","unfilling","stability","expansion","pioneering","unclassified","unsupported_region")
SETTINGS=("background_buffer200","background_full_WCVP")
ENDS=C.ENDPOINTS
TRAITS=("chroma","angle","outline")
YC=["y"+str(i) for i in range(len(ENDS))]
MIN_TARGET,MIN_BLOCKS=C.MIN_TARGET,C.MIN_BLOCKS
COMPARISONS=("core95_all","core95_within_stability","stability_vs_expansion","stability_vs_pioneering")

def raw_targets(sp,f,tr,edges,en,ei):
    cf=f.dropna(subset=list(VARIABLES))
    sn0,si0=[cf[cf.range_state==k] for k in A.RANGES]
    nat,inv=F.raw_pca(tr,edges,en,ei,sn0,si0)["records"]
    sn,si=[R.eligible(f[f.range_state==k]) for k in A.RANGES]
    assert (len(sn),len(si))==F.COUNTS[sp]
    lab=F.labels(si,tr,edges,nat,inv,"core95")
    assert tuple(int((lab==k).sum()) for k in (0,1,-1))==P0.EXPECTED[sp]
    g,base=C.original_local(si,lab)
    assert tuple(int((base&(lab==k)).sum()) for k in (0,1))=={"Cirsium arvense":(6689,6547),"Cirsium vulgare":(9705,7184)}[sp]
    y,z=F.zscale(sn[R.cols()].to_numpy(float),si[R.cols()].to_numpy(float))
    cut=np.quantile(y,[.2,.8],axis=0)
    prof=C.profiles(z,cut)
    geo=R.km(cKDTree(R.unit(sn.latitude,sn.longitude)).query(R.unit(si.latitude,si.longitude),k=1)[0])
    p=pd.DataFrame(si[list(VARIABLES)].to_numpy(float),columns=G.CLIM)
    p[YC]=prof
    p["species"]=sp;p["raw_index"]=np.arange(len(si));p["region"]=si.tdwg1.map(REGIONS)
    p["core95"]=lab;p["user_id"]=si.user_id.to_numpy();p["latitude"]=si.latitude.to_numpy();p["longitude"]=si.longitude.to_numpy()
    p["block"]=R.block(si);p["log_native_geographic_km"]=np.log1p(geo)
    assert p.region.notna().all()
    print("PASS original raw observation cohort and local core95 support",sp,len(sn),len(si),flush=True)
    return p

def prepare():
    auth=authority_source((ROOT/"private/authority350.zip").read_bytes())
    full=pd.read_csv(ROOT/"private/focal_wild.csv.gz",dtype={"obs_id":str,"user_id":str},low_memory=False)
    assert len(full)==297622 and full.obs_id.is_unique and full.user_id.notna().all()
    full["_cell"]=angular_cells(full.latitude,full.longitude)
    land=background_mesh(auth)
    full,land,_=apply_original_five_CHELSA(full,land,source_meta=Path("analysis/v4/environment_source_metadata.json"),work=ROOT/"private/rasters")
    measured=A.load_three_axis(ROOT/"private/original-measured.csv.gz")
    full=full.drop(columns=[k for k in measured if k!="obs_id"],errors="ignore").merge(measured,on="obs_id",how="left",validate="one_to_one")
    full=full.sort_values("obs_id",kind="stable")
    wild=full.drop_duplicates(["taxon_name","range_state","_cell","user_id"]).copy()
    assert len(wild)==144178
    old=json.loads(Path("analysis/v4/results/20261021_unified_abcde/S2_TWO_SPECIES_FULL_WCVP_NICHE_VERIFIED_20261021.json").read_text())
    rng=np.random.default_rng(SEED);rows=[];coverage=[];raw=[]
    # A seeded area thinning of 0.5-degree lat/lon background points
    # avoids high-latitude overrepresentation; no fitted outcomes involved.
    land["_area_accept"]=rng.random(len(land))<=land._area_weight.to_numpy()
    for sp,f in wild.groupby("taxon_name",sort=True):
        f=f.dropna(subset=list(VARIABLES));sn=f[f.range_state=="native"];si=f[f.range_state=="introduced"]
        env,_=_background_species_audit(auth,land.dropna(subset=list(VARIABLES)),sp,land)
        en=env[env._range=="native"];ei=env[env._range=="introduced"]
        tr,edges,nat,inv=_pca_env_2d(en,ei,sn,si,return_grid=True)
        np.testing.assert_allclose(np.minimum(nat,inv).sum(),old["species"][sp]["PCA_env_background_corrected_Schoener_D"],atol=1e-5)
        n=make_joint_cells(sn);t=make_joint_cells(si)
        assert (len(n),len(t))==EXPECTED[sp][:2]
        y=n[T].to_numpy(float);mu=y.mean(0);sd=y.std(0);assert (sd>0).all()
        n["old_core95"]=np.nan
        add(rows,sp,"native","trait",n,n[list(VARIABLES)].to_numpy(),(y-mu)/sd)
        # Recover original majority-cell climate label for transparent crosswalk.
        co=tr(si);uv=np.column_stack([np.searchsorted(e,co[:,k],side="right")-1 for k,e in enumerate(edges)])
        for k,e in enumerate(edges):uv[co[:,k]==e[-1],k]=len(e)-2
        inside=np.all((uv>=0)&(uv<np.array([len(e)-1 for e in edges])),axis=1)
        lab=si.loc[inside].copy()
        lab["novel"]=(~_probability_content(nat,.95)[uv[inside,0],uv[inside,1]]).astype(int)
        lc=make_cells(lab);lc=lc.loc[lc.novel!=.5]
        assert int((lc.novel==1).sum())=={"Cirsium arvense":30,"Cirsium vulgare":190}[sp]
        t=t.merge(lc[["i","j","novel"]].rename(columns={"novel":"old_core95"}),on=["i","j"],how="left",validate="one_to_one")
        joint=keys(si.loc[si[T[0]].between(0,180)].dropna(subset=T))
        rg=joint.groupby(["i","j"]).tdwg1.agg(["first","nunique"]).reset_index()
        t=t.merge(rg,on=["i","j"],validate="one_to_one");assert len(t)==EXPECTED[sp][1]
        ambiguous=int((t["nunique"]!=1).sum())
        coverage.append(dict(species=sp,region="all",kind="trait_cell_assignment",cells=len(t),ambiguous_cells=ambiguous))
        t=t[t["nunique"]==1].copy()
        o=occurrences(sn);q=occurrences(si)
        add(rows,sp,"native","occurrence",o,o[list(VARIABLES)].to_numpy())
        for name,bg,fo in [("native",en,sn)]+[(REGIONS[int(k)],ei[ei.TDWG_level1==k],si[si.tdwg1==k]) for k in sorted(si.tdwg1.unique())]:
            # Only original authority-allowed native/introduced TDWG polygons,
            # within terrestrial 200-km buffer of all eligible occurrences.
            sel=distance_mask(bg,fo,200.)
            for setting,mask in (("background_buffer200",sel),("background_full_WCVP",np.ones(len(bg),bool))):
                z=bg.loc[mask&bg._area_accept.to_numpy()]
                coverage.append(dict(species=sp,region=name,kind=setting,cells=len(z),mesh_before_area_thinning=int(mask.sum()),
                    unthinned_area=float(bg.loc[mask,"_area_weight"].sum())))
                if len(z):add(rows,sp,name,setting,z,z[list(VARIABLES)].to_numpy())
            if name=="native":continue
            k=int(fo.tdwg1.iloc[0]);oc=q[(q.region==k)&(q.region_count==1)];tc=t[t["first"]==k]
            coverage.append(dict(species=sp,region=name,kind="climate_occurrence_cells",cells=len(oc),blocks=oc.block.nunique()))
            coverage.append(dict(species=sp,region=name,kind="trait_cells",cells=len(tc),blocks=tc.block.nunique()))
            if len(oc):add(rows,sp,name,"occurrence",oc,oc[list(VARIABLES)].to_numpy())
            if len(tc):add(rows,sp,name,"trait",tc,tc[list(VARIABLES)].to_numpy(),(tc[T].to_numpy()-mu)/sd)
        raw.append(raw_targets(sp,full.loc[full.taxon_name==sp],tr,edges,en,ei))
        print(sp,"original cells",len(n),EXPECTED[sp][1],"ambiguous destination cells",ambiguous,flush=True)
    PRIVATE.mkdir(parents=True,exist_ok=True)
    pd.concat(rows,ignore_index=True).to_csv(PRIVATE/"input.csv",index=False)
    pd.DataFrame(coverage).to_csv(OUT/"source_coverage.csv",index=False)
    pd.concat(raw,ignore_index=True).to_csv(PRIVATE/"raw_targets.csv",index=False)
    print("PASS original R cohort sizes and core95 replay; private regional inputs prepared",flush=True)

def local_support(f,lab,g):
    """Symmetric opposite-arm proximity WITHIN destination and spatial block.
    No response-dependent filtering, unique pair assignment or cell average.
    """
    xyz=R.unit(f.latitude,f.longitude);keep=np.zeros(len(f),bool)
    for s in np.unique(g[lab>=0]):
        a=np.flatnonzero((g==s)&(lab==0));b=np.flatnonzero((g==s)&(lab==1))
        if not len(a) or not len(b):continue
        keep[a]=cKDTree(xyz[b]).query(xyz[a],k=1)[0]<=R.chord(R.LOCAL)+1e-12
        keep[b]=cKDTree(xyz[a]).query(xyz[b],k=1)[0]<=R.chord(R.LOCAL)+1e-12
    return keep

def coverage(f,m):
    a=f.loc[m];return dict(records=len(a),blocks=a.block.nunique(),observers=a.user_id.nunique(),
      occupied_cells=len(np.unique(G.angular_cells(a.latitude,a.longitude))) if len(a) else 0)

def arm_weights(f,lab,g,observer):
    # Each eligible stratum has equal weight and each arm has half its weight.
    w=np.zeros(len(f));ids=np.unique(g);k=len(ids)
    for s in ids:
        for a in (0,1):
            idx=np.flatnonzero((g==s)&(lab==a));assert len(idx)>0
            w[idx]=(E.weights(f.user_id.to_numpy()[idx]) if observer else np.ones(len(idx))/len(idx))/(2*k)
    assert np.isclose(w.sum(),1) and np.isclose(w[lab==0].sum(),.5) and np.isclose(w[lab==1].sum(),.5)
    return w

def label_contrast(f,cat,name):
    lab=f.core95.to_numpy().copy()
    if name=="core95_all":return lab
    if name=="core95_within_stability":return np.where(cat=="stability",lab,-1)
    target={"stability_vs_expansion":"expansion","stability_vs_pioneering":"pioneering"}[name]
    return np.where(cat=="stability",0,np.where(cat==target,1,-1))

def compare(sp,setting,name,f,cat,out):
    lab=label_contrast(f,cat,name)
    g=np.array([f"{a}:{b}" for a,b in zip(f.region,f.block)])
    keep=local_support(f,lab,g)
    for region in ("all",*sorted(f.region.unique())):
        a=np.ones(len(f),bool) if region=="all" else f.region.to_numpy()==region
        for k in (0,1):
            before=coverage(f,a&(lab==k));after=coverage(f,a&keep&(lab==k))
            out["support"].append(dict(species=sp,background=setting,contrast=name,region=region,arm=k,
              **{"candidate_"+x:v for x,v in before.items()},**{"retained_"+x:v for x,v in after.items()}))
    if not keep.any():return
    f=f.loc[keep].reset_index(drop=True);lab=lab[keep];g=g[keep];bl=f.block.to_numpy()
    n=np.bincount(lab,minlength=2);ng=len(np.unique(bl));ns=len(np.unique(g))
    ok=min(n)>=MIN_TARGET and ng>=MIN_BLOCKS
    report=min(n)>=MIN_TARGET and ng>=3
    for mode in ("equal_stratum_observer","equal_stratum_records"):
        w=arm_weights(f,lab,g,mode.endswith("observer"))
        y=f[YC].to_numpy(float);geo=f.log_native_geographic_km.to_numpy()
        meta=dict(species=sp,background=setting,contrast=name,weight=mode,
                  reference_records=int(n[0]),comparison_records=int(n[1]),blocks=ng,strata=ns,
                  status="conditional_pointwise" if ok else "descriptive_only" if report else "insufficient_support")
        # Equal stratum/arm weights reproduce mean of stratum differences.
        ids=np.unique(g);d=[];b=[]
        for s in ids:
            a=(g==s)&(lab==0);c=(g==s)&(lab==1)
            assert a.any() and c.any()
            d.append(np.average(y[c],axis=0,weights=w[c])-np.average(y[a],axis=0,weights=w[a]))
            b.append(bl[a][0])
        d=np.stack(d);b=np.array(b)
        aa=np.average(y[lab==0],axis=0,weights=w[lab==0]);bb=np.average(y[lab==1],axis=0,weights=w[lab==1])
        np.testing.assert_allclose(bb-aa,d.mean(0),atol=1e-10)
        # Geo adjustment of same response and same support, no model search.
        cg=R.center(geo,g,w);sd=np.sqrt(np.average(cg*cg,weights=w))
        xx=np.column_stack((lab,geo/sd)) if sd>1e-10 else None
        for j,ep in enumerate(ENDS):
            row=dict(**meta,endpoint=ep,reference=float(aa[j]) if report else np.nan,
                     comparison=float(bb[j]) if report else np.nan,delta=float(bb[j]-aa[j]) if report else np.nan)
            if ok:
                q=E.estimate(d[:,j],b,np.ones(len(b)),SEED)
                row.update(lo=q["lo"],hi=q["hi"])
                # Two-way block/observer uncertainty under the original
                # weighted linear projection; suppress invalid covariance.
                try:
                    q=R.fit(lab[:,None],y[:,j],g,bl,f.user_id.to_numpy(),w,standardize=False)
                    np.testing.assert_allclose(q[0][0],bb[j]-aa[j],atol=1e-9)
                    row.update(two_way_lo=q[3][0],two_way_hi=q[4][0])
                    if xx is not None:
                        q=R.fit(xx,y[:,j],g,bl,f.user_id.to_numpy(),w,standardize=False)
                        row.update(geo_adjusted_delta=q[0][0],geo_adjusted_lo=q[3][0],geo_adjusted_hi=q[4][0],
                                   geo_slope=q[0][1],geo_slope_lo=q[3][1],geo_slope_hi=q[4][1],condition=q[6])
                except (ValueError,np.linalg.LinAlgError):pass
            out["contrasts"].append(row)
        # Continuous marginal distribution as a descriptive CDF curve,
        # same observation weights and unchanged native SD scale. No bins,
        # pointwise threshold tests or density-bandwidth selection.
        if report:
            for j,t in enumerate(TRAITS):
                for v in np.linspace(-3,3,121):
                    a=float(np.average(y[lab==0,j]<=v,weights=w[lab==0]))
                    c=float(np.average(y[lab==1,j]<=v,weights=w[lab==1]))
                    out["cdf"].append(dict(**meta,trait=t,native_z=float(v),reference_cdf=a,comparison_cdf=c,delta=c-a))
        out["balance"].append(dict(**meta,geographic_log_difference=float(np.average(geo[lab==1],weights=w[lab==1])-np.average(geo[lab==0],weights=w[lab==0])),
                                    geographic_within_stratum_sd=float(sd)))

def summarize():
    d=pd.read_csv(PRIVATE/"raw_targets.csv",dtype={"user_id":str})
    labels=pd.read_csv(PRIVATE/"raw_classified.csv")
    assert not labels.duplicated(["species","raw_index","background"]).any()
    assert len(d)==84654 and not d.duplicated(["species","raw_index"]).any()
    out={k:[] for k in ("category_counts","support","contrasts","cdf","balance")}
    for sp,f in d.groupby("species",sort=True):
        f=f.reset_index(drop=True)
        for setting in SETTINGS:
            q=labels[(labels.species==sp)&(labels.background==setting)].set_index("raw_index").category
            cat=q.reindex(f.raw_index).fillna("unsupported_region").to_numpy()
            assert set(cat)<=set(CATEGORIES)
            for reg in ("all",*sorted(f.region.unique())):
                rg=np.ones(len(f),bool) if reg=="all" else f.region.to_numpy()==reg
                for k in CATEGORIES:
                    for legacy in (-1,0,1):
                        m=rg&(cat==k)&(f.core95.to_numpy()==legacy)
                        out["category_counts"].append(dict(species=sp,background=setting,region=reg,category=k,core95=legacy,**coverage(f,m)))
            for name in COMPARISONS:compare(sp,setting,name,f,cat,out)
    for k,v in out.items():
        q=pd.DataFrame(v)
        assert not set(q)&{"i","j","block","raw_index","obs_id","user_id","latitude","longitude"}
        q.to_csv(OUT/(k+".csv"),index=False)
        if k=="contrasts":print(q[q.endpoint=="chroma_low"].to_string(index=False),flush=True)
        if k=="support":print(q[q.region=="all"].to_string(index=False),flush=True)
    (OUT/"receipt.json").write_text(json.dumps(dict(status="COMPLETE",climate_replay_run=48302223610,
       original_joint_records=161089,introduced_records=84654,observations_not_cell_medians=True,
       climate_fit="unchanged regional all-wild reference; projected individual observation climates",
       local_support="same TDWG destination and 20 degree block, <=100 km opposite arm; all eligible observations",
       endpoints=list(ENDS),comparisons=COMPARISONS,conditional_interval_gate=[MIN_TARGET,MIN_BLOCKS],
       limits="pointwise retrospective photo frequency; no causal or fitness inference; not independent replication",
       no_new_p_values=True,aggregate_only=True),indent=2)+"\n")
def self_test():
    G.self_test()
    f=pd.DataFrame(dict(latitude=[0.,0.,0.,0.,0.],longitude=[0.,.1,.5,2.,.2],
         user_id=["a","a","b","c","d"],block=[1,1,1,1,2]))
    lab=np.array([0,0,1,1,1]);g=np.array(["r:1"]*4+["r:2"])
    k=local_support(f,lab,g);np.testing.assert_array_equal(k,[True,True,True,False,False])
    w=arm_weights(f.loc[k].reset_index(drop=True),lab[k],g[k],True)
    np.testing.assert_allclose(w,[.25,.25,.5])
    print("PASS observation-level local support and equal arm/observer weighting",flush=True)
if __name__=="__main__":
    OUT.mkdir(parents=True,exist_ok=True)
    if "--self-test" in sys.argv:self_test()
    elif "--summarize" in sys.argv:summarize()
    else:prepare()
