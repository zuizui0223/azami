"""Replay regional R climate classification, then audit ORIGINAL R4 pairs.
No changed matching, phenotype fit, thresholds, or new significance tests.
Private cell joins and pair arrays stay inside runner.
"""
from pathlib import Path
import json,sys
import numpy as np
import pandas as pd
from analysis.v5 import part2_regional_niche_prepare as G
from analysis.v5 import phenotype_continuous_enrichment as EN
from analysis.v5.v143_core95_boundary_profile import aligned_core,load_ref,read
from analysis.v5.v143_shared_support_redistribution import blocks_ci,FOCUSED,F_SHA
ROOT,EXPECTED,VARIABLES,T=G.ROOT,G.EXPECTED,G.VARIABLES,G.T
authority_source,angular_cells,background_mesh=G.authority_source,G.angular_cells,G.background_mesh
apply_original_five_CHELSA,make_cells,make_joint_cells=G.apply_original_five_CHELSA,G.make_cells,G.make_joint_cells
_background_species_audit,_pca_env_2d,_probability_content=G._background_species_audit,G._pca_env_2d,G._probability_content
SEED,REGIONS,keys,occurrences,distance_mask=G.SEED,G.REGIONS,G.keys,G.occurrences,G.distance_mask
OUT=ROOT/"part2_regional_r4_bridge"
PRIVATE=ROOT/"private/regional_r4_bridge"
BASE=ROOT/"baseline_regional_niche"
TRAITS=("chroma","angle","outline")
CATEGORIES=("unoccupied","abandonment","unfilling","stability","expansion","pioneering","unclassified","unsupported_region")
SETTINGS=("background_buffer200","background_full_WCVP")
MIN_PAIRS=20
MIN_BLOCKS=8
def add(rows,sp,group,kind,frame,clim,trait=None):
    G.add(rows,sp,group,kind,frame,clim,trait)
    # These keys are written ONLY to the private input.
    rows[-1]["i"]=frame.i.to_numpy() if "i" in frame else -1
    rows[-1]["j"]=frame.j.to_numpy() if "j" in frame else -1
def original_pairs(sp,sn,si,env):
    c=aligned_core(sn,si,env);native=make_joint_cells(sn)
    expected=30 if sp.endswith("arvense") else 146
    pairs=EN.match_cells(c);l=np.concatenate([a for a,b in pairs]);h=np.concatenate([b for a,b in pairs])
    blocks=c.iloc[l].block.to_numpy()
    np.testing.assert_array_equal(blocks,c.iloc[h].block.to_numpy())
    assert len(l)==expected and len(native)==EXPECTED[sp][0]
    nv,ni,nw=EN.joint_records(EN.eligible(sn),native,EN.COLS,False)
    iv,ii,_=EN.joint_records(EN.eligible(si),c,EN.COLS,False)
    cuts,lo,hi=EN.native_cuts(nv,nw)
    nc,valid=EN.rank_codes(nv,cuts,lo,hi);assert valid.all()
    support=np.bincount(nc,minlength=EN.K)>0;assert support.sum()==125
    hist,tot,keep=EN.cell_hist(iv,ii,len(c),cuts,lo,hi,support)
    np.testing.assert_allclose(hist[np.r_[l,h]].sum(1),1,atol=1e-10)
    df=pd.DataFrame(dict(species=sp,block=blocks,
        left_i=c.iloc[l].i.to_numpy(),left_j=c.iloc[l].j.to_numpy(),
        right_i=c.iloc[h].i.to_numpy(),right_j=c.iloc[h].j.to_numpy(),
        left_records=keep[l],right_records=keep[h]))
    with load_ref(FOCUSED,F_SHA) as z:
        old=read(z,"novel_tail_all_traits");old=old[old.species==sp];assert len(old)==6
        for trait in TRAITS:
            j=EN.NAMES.index(trait);rank=(np.arange(EN.K)//(5**(2-j)))%5
            for tail,bin_id in (("low",0),("high",4)):
                m=rank==bin_id;a=hist[l][:,m].sum(1);b=hist[h][:,m].sum(1)
                ref=old[(old.trait==trait)&(old.contrast=="novel_"+tail)].iloc[0]
                np.testing.assert_allclose([a.mean(),b.mean(),(b-a).mean(),keep[l].sum(),keep[h].sum()],
                  [ref.reference,ref.comparison,ref.difference,ref.reference_records,ref.comparison_records],atol=1e-10,rtol=1e-8)
                df["left_"+trait+"_"+tail]=a;df["right_"+trait+"_"+tail]=b
    print("PASS archived R4 all six tail contrasts and exact pair counts",sp,len(l),flush=True)
    return df

def prepare():
    auth=authority_source((ROOT/"private/authority350.zip").read_bytes())
    wild=pd.read_csv(ROOT/"private/focal_wild.csv.gz",dtype={"obs_id":str},low_memory=False)
    assert len(wild)==297622
    wild["_cell"]=angular_cells(wild.latitude,wild.longitude)
    wild=wild.sort_values("obs_id").drop_duplicates(["taxon_name","range_state","_cell","user_id"]).copy()
    assert len(wild)==144178
    land=background_mesh(auth)
    wild,land,_=apply_original_five_CHELSA(wild,land,source_meta=Path("analysis/v4/environment_source_metadata.json"),work=ROOT/"private/rasters")
    measured=EN.load_three_axis(ROOT/"private/original-measured.csv.gz")
    wild=wild.drop(columns=[k for k in measured if k!="obs_id"],errors="ignore").merge(measured,on="obs_id",how="left",validate="one_to_one")
    old=json.loads(Path("analysis/v4/results/20261021_unified_abcde/S2_TWO_SPECIES_FULL_WCVP_NICHE_VERIFIED_20261021.json").read_text())
    rng=np.random.default_rng(SEED);rows=[];coverage=[];pairs=[]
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
        pairs.append(original_pairs(sp,sn,si,env))
        print(sp,"original cells",len(n),EXPECTED[sp][1],"ambiguous destination cells",ambiguous,flush=True)
    PRIVATE.mkdir(parents=True,exist_ok=True)
    pd.concat(rows,ignore_index=True).to_csv(PRIVATE/"input.csv",index=False)
    pd.DataFrame(coverage).to_csv(OUT/"source_coverage.csv",index=False)
    pd.concat(pairs,ignore_index=True).to_csv(PRIVATE/"pairs.csv",index=False)
    print("PASS original R cohort sizes and core95 replay; private regional inputs prepared",flush=True)

def summarize():
    pairs=pd.read_csv(PRIVATE/"pairs.csv")
    labels=pd.read_csv(PRIVATE/"classified.csv")
    assert not labels.duplicated(["species","i","j","background"]).any()
    support=[];freq=[];cross=[];decomp=[]
    for sp,p in pairs.groupby("species",sort=True):
        p=p.reset_index(drop=True)
        for setting in SETTINGS:
            q=labels[(labels.species==sp)&(labels.background==setting)].set_index(["i","j"]).category
            left=q.reindex(pd.MultiIndex.from_frame(p[["left_i","left_j"]])).fillna("unsupported_region").to_numpy()
            right=q.reindex(pd.MultiIndex.from_frame(p[["right_i","right_j"]])).fillna("unsupported_region").to_numpy()
            assert set(left)<=set(CATEGORIES) and set(right)<=set(CATEGORIES)
            for a in CATEGORIES:
                for b in CATEGORIES:
                    m=(left==a)&(right==b)
                    cross.append(dict(species=sp,background=setting,analogous_category=a,novel_category=b,pairs=int(m.sum())))
            both=(left=="stability")&(right=="stability")
            ep=(left=="stability")&np.isin(right,["expansion","pioneering"])
            other=~(both|ep)
            assert np.all(both.astype(int)+ep.astype(int)+other.astype(int)==1)
            groups=(("all_pairs",np.ones(len(p),bool)),("both_stability",both),
                    ("stability_to_expansion_or_pioneering",ep),("other_or_unsupported",other))
            for name,m in groups:
                ng=p.loc[m,"block"].nunique();count=int(m.sum());ok=count>=MIN_PAIRS and ng>=MIN_BLOCKS
                support.append(dict(species=sp,background=setting,subset=name,pairs=count,blocks=ng,
                    analogous_records=int(p.loc[m,"left_records"].sum()),novel_records=int(p.loc[m,"right_records"].sum()),
                    status="conditional_descriptive_interval" if ok else "insufficient_support"))
                for trait in TRAITS:
                    for tail in ("low","high"):
                        a=p["left_"+trait+"_"+tail].to_numpy();b=p["right_"+trait+"_"+tail].to_numpy()
                        v=b-a
                        lo,hi=blocks_ci(v[m],p.block.to_numpy()[m]) if ok else (np.nan,np.nan)
                        freq.append(dict(species=sp,background=setting,subset=name,trait=trait,tail=tail,
                            pairs=count,blocks=ng,analogous=float(a[m].mean()) if count>=5 else np.nan,
                            novel=float(b[m].mean()) if count>=5 else np.nan,
                            delta=float(v[m].mean()) if count>=5 else np.nan,lo=lo,hi=hi,
                            status="conditional_descriptive_interval" if ok else "insufficient_support"))
            for trait in TRAITS:
                for tail in ("low","high"):
                    v=p["right_"+trait+"_"+tail].to_numpy()-p["left_"+trait+"_"+tail].to_numpy()
                    terms=[float(v[m].sum()/len(v)) for m in (both,ep,other)]
                    np.testing.assert_allclose(sum(terms),v.mean(),atol=1e-12)
                    # Do not expose a very small subset's individual phenotype summaries.
                    decomp.append(dict(species=sp,background=setting,trait=trait,tail=tail,
                       total_delta=float(v.mean()),both_stability_contribution=terms[0] if both.sum()>=5 else np.nan,
                       remaining_contribution=float(v[~both].sum()/len(v)) if (~both).sum()>=5 else np.nan,
                       identity_verified=True))
    for k,v in (("pair_crosswalk",cross),("pair_support",support),("tail_contrasts",freq),("decomposition",decomp)):
        d=pd.DataFrame(v);assert not set(d)&{"i","j","block","obs_id","user_id"}
        d.to_csv(OUT/(k+".csv"),index=False)
        if k=="pair_support" or k=="tail_contrasts":
            print(d if k=="pair_support" else d[(d.trait=="chroma")&(d.tail=="low")],flush=True)
    (OUT/"receipt.json").write_text(json.dumps(dict(status="COMPLETE",regional_replay_run=48302223610,
      original_tail_reference_sha256=F_SHA,original_pair_counts={"CA":30,"CV":146},
      classification="original full-cell climate medians, regional ecospat replay; pairs unchanged",
      no_rematching=True,no_new_fit=True,no_new_p_values=True,interval_gate=[MIN_PAIRS,MIN_BLOCKS],
      limitations="retrospective subset of matched cells; no causal or adaptive inference",
      aggregate_only=True),indent=2)+"\n")
if __name__=="__main__":
    OUT.mkdir(parents=True,exist_ok=True)
    if "--self-test" in sys.argv:G.self_test()
    elif "--summarize" in sys.argv:summarize()
    else:prepare()
