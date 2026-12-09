"""Regional climate niche dynamics support, retaining original R3 phenotype cohort.
Private intermediate climate and phenotype rows never leave the runner.
Occurrence niche uses all wild records, independently of trait eligibility.
"""
from pathlib import Path
import sys,json,hashlib
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
import requests
from analysis.v5.part2_r_hypervolume_prepare import (
    ROOT,EXPECTED,VARIABLES,T,authority_source,angular_cells,background_mesh,
    apply_original_five_CHELSA,make_cells,_background_species_audit,_pca_env_2d,
    _probability_content,make_joint_cells)
from analysis.v5 import v143_part2_raw_observations as R
OUT=ROOT/"part2_regional_niche_r"
PRIVATE=ROOT/"private/regional_niche"
SEED=20261209
REGIONS={1:"Europe",2:"Africa",3:"Temperate_Asia",4:"Tropical_Asia",
         5:"Australasia",6:"Pacific_TDWG6",7:"North_America",8:"South_America",9:"Antarctica"}
CLIM=["c"+str(i) for i in range(1,6)]
TRAITS=["x"+str(i) for i in range(1,4)]
def keys(f):
    f=f.copy()
    f["i"]=np.minimum(179,np.floor(f.latitude+90)).astype(int)
    f["j"]=np.floor((f.longitude+180)%360).astype(int)
    return f
def occurrences(f):
    f=keys(f)
    # Climate-only representative of each occupied cell. Cells crossing
    # destination boundaries are not assigned a region by phenotype.
    g=f.groupby(["i","j"],sort=True)
    c=g[list(VARIABLES)+["latitude","longitude"]].median().reset_index()
    c["region"]=g.tdwg1.first().to_numpy().astype(int)
    c["region_count"]=g.tdwg1.nunique().to_numpy()
    c["block"]=c.i.floordiv(20)*18+c.j.floordiv(20)
    return c
def distance_mask(bg,f,km):
    if not len(bg) or not len(f):return np.zeros(len(bg),bool)
    b=R.unit(bg.latitude,bg.longitude)
    x=R.unit(f.latitude,f.longitude)
    return cKDTree(x).query(b,k=1)[0]<=R.chord(km)+1e-12
def add(rows,sp,group,kind,frame,clim,trait=None):
    p=pd.DataFrame(clim,columns=CLIM)
    p["species"]=sp;p["region"]=group;p["kind"]=kind
    p["block"]=frame.block.to_numpy() if "block" in frame else -1
    for k in TRAITS:p[k]=np.nan
    p["old_core95"]=np.nan
    if trait is not None:
        p[TRAITS]=trait;p["old_core95"]=frame.old_core95.to_numpy()
    rows.append(p)
def history():
    """Public source inventory only; no guessed country-to-continent joins."""
    url="https://zenodo.org/records/10039630/files/GlobalAlienSpeciesFirstRecordDatabase_v3.1_freedata.xlsx?download=1"
    expected="a112cb0dabee93db49b2de6ecf3c0829"
    receipt=dict(url=url,doi="10.5281/zenodo.10039630",expected_md5=expected)
    try:
        import io
        r=requests.get(url,timeout=(20,90));r.raise_for_status()
        raw=r.content;receipt["md5"]=hashlib.md5(raw).hexdigest()
        if receipt["md5"]!=expected:raise ValueError("public FirstRecords source MD5 mismatch")
        book=pd.ExcelFile(io.BytesIO(raw),engine="openpyxl")
        receipt["sheets"]=book.sheet_names
        found=[]
        for sheet in book.sheet_names:
            head=pd.read_excel(book,sheet_name=sheet,nrows=20,header=None)
            for i in range(len(head)):
                cols={str(v).strip() for v in head.iloc[i]}
                if {"TaxonName","Region","FirstRecord"}.issubset(cols):
                    d=pd.read_excel(book,sheet_name=sheet,header=i)
                    d.columns=[str(v).strip() for v in d.columns]
                    wanted=d.TaxonName.astype(str).str.strip().isin(EXPECTED)
                    keep=[k for k in ("TaxonName","Region","FirstRecord","FirstRecord_orig") if k in d]
                    sub=d.loc[wanted,keep].copy();sub["source_sheet"]=sheet
                    found.append(sub);break
        if not found:raise ValueError("no verified TaxonName/Region/FirstRecord schema")
        d=pd.concat(found,ignore_index=True)
        d.to_csv(OUT/"first_records_exact_names.csv",index=False)
        receipt.update(status="SOURCE_VERIFIED",rows=len(d),counts=d.TaxonName.value_counts().to_dict(),
            interpretation="first recorded established alien; not introduction date; no guessed regional join")
    except Exception as e:
        receipt.update(status="SOURCE_NOT_VERIFIED",reason=str(e)[:400])
    (OUT/"first_records_receipt.json").write_text(json.dumps(receipt,indent=2)+"\n")
    print("FirstRecords",receipt,flush=True)
def prepare():
    auth=authority_source((ROOT/"private/authority350.zip").read_bytes())
    wild=pd.read_csv(ROOT/"private/focal_wild.csv.gz",dtype={"obs_id":str},low_memory=False)
    assert len(wild)==297622
    wild["_cell"]=angular_cells(wild.latitude,wild.longitude)
    wild=wild.sort_values("obs_id").drop_duplicates(["taxon_name","range_state","_cell","user_id"]).copy()
    assert len(wild)==144178
    land=background_mesh(auth)
    wild,land,_=apply_original_five_CHELSA(wild,land,source_meta=Path("analysis/v4/environment_source_metadata.json"),work=ROOT/"private/rasters")
    measured=pd.read_csv(ROOT/"private/original-measured.csv.gz",usecols=["obs_id",*T],dtype={"obs_id":str})
    wild=wild.drop(columns=T,errors="ignore").merge(measured,on="obs_id",how="left",validate="one_to_one")
    old=json.loads(Path("analysis/v4/results/20261021_unified_abcde/S2_TWO_SPECIES_FULL_WCVP_NICHE_VERIFIED_20261021.json").read_text())
    rng=np.random.default_rng(SEED);rows=[];coverage=[]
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
        print(sp,"original cells",len(n),EXPECTED[sp][1],"ambiguous destination cells",ambiguous,flush=True)
    PRIVATE.mkdir(parents=True,exist_ok=True)
    pd.concat(rows,ignore_index=True).to_csv(PRIVATE/"input.csv",index=False)
    pd.DataFrame(coverage).to_csv(OUT/"source_coverage.csv",index=False)
    print("PASS original R cohort sizes and core95 replay; private regional inputs prepared",flush=True)
def self_test():
    a=pd.DataFrame({"latitude":[0.,0.,0.],"longitude":[179.8,-179.8,0.]})
    f=pd.DataFrame({"latitude":[0.],"longitude":[179.9]})
    np.testing.assert_array_equal(distance_mask(a,f,200),[True,True,False])
    print("PASS spherical 200-km support incl dateline",flush=True)
if __name__=="__main__":
    OUT.mkdir(parents=True,exist_ok=True)
    if "--self-test" in sys.argv:self_test()
    elif "--history" in sys.argv:history()
    else:prepare()
