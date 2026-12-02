"""Private-source licence census; emits only counts, not source records."""
import os, io, json, zipfile
from pathlib import Path
import pandas as pd
from analysis.v4.native_introduced_opportunity import (
    decrypt_checked, ORIGINAL_SHA, ORIGINAL_SEALED_SHA, ORIGINAL_AAD,
    source_photos, source_roster, authority_source, angular_cells,
    SOURCE_PHOTOS, SOURCE_N, NATIVE_N, AUTHORITY_ARTIFACT_ZIP_SHA
)
PRIVATE=Path("work/submission/private")
OUT=Path("work/submission/licence_census")
KNOWN={"cc0","cc-by","cc-by-nc","cc-by-sa","cc-by-nc-sa","cc-by-nd","cc-by-nc-nd"}
def normalize(s):
    a=s.fillna("").astype(str).str.strip().str.lower()
    a=a.replace({"":"missing_or_unspecified","none":"missing_or_unspecified",
                 "null":"missing_or_unspecified","all rights reserved":"all_rights_reserved",
                 "all-rights-reserved":"all_rights_reserved"})
    return a.where(a.isin(KNOWN|{"missing_or_unspecified","all_rights_reserved"}),"other_or_unrecognized")
def main():
    blob=decrypt_checked((PRIVATE/"original-metadata.aesgcm").read_bytes(),
        os.environ["AZAMI_METADATA_KEY"],ORIGINAL_SEALED_SHA,ORIGINAL_SHA,ORIGINAL_AAD)
    with zipfile.ZipFile(io.BytesIO(blob)) as z, z.open("photo_metadata_merged.csv") as f:
        columns=pd.read_csv(f,nrows=0).columns
    requested=["obs_id","photo_id","observation_license_code","photo_license_code","photo_attribution"]
    present={c:bool(c in columns) for c in requested}
    if not all(present[c] for c in requested[:2]):
        raise ValueError("Missing original identity fields")
    with zipfile.ZipFile(io.BytesIO(blob)) as z, z.open("photo_metadata_merged.csv") as f:
        lic=pd.read_csv(f,usecols=[c for c in requested if present[c]],dtype=str,low_memory=False)
    assert len(lic)==SOURCE_PHOTOS and lic.obs_id.nunique()==SOURCE_N and lic.photo_id.is_unique
    for c in requested[2:]:
        if not present[c]: lic[c]=pd.NA
    lic["observation_class"]=normalize(lic.observation_license_code)
    lic["photo_class"]=normalize(lic.photo_license_code)
    lic["attribution_present"]=lic.photo_attribution.fillna("").str.strip().ne("")
    # Conflicting archived observation licence entries are not resolved by choosing a photo.
    a=lic.groupby("obs_id",sort=False).observation_class.agg(["first","nunique"])
    a["class"]=a["first"].where(a["nunique"].eq(1),"conflicting_source_rows")
    photos=source_photos(blob)
    del blob
    auth=authority_source((PRIVATE/"authority350.zip").read_bytes())
    roster=source_roster(photos,auth)
    del photos
    native=roster.loc[roster.native_primary].copy()
    focal=roster.loc[roster.taxon_name.isin(["Cirsium arvense","Cirsium vulgare"])&
        roster.eligibility_reason.isin(["include","range_introduced"])].copy()
    focal["range_state"]=focal.native_primary.map({True:"native",False:"introduced"})
    assert len(native)==NATIVE_N and len(focal)==297622
    focal["_cell"]=angular_cells(focal.latitude,focal.longitude)
    dedup=focal.sort_values("obs_id").drop_duplicates(["taxon_name","range_state","_cell","user_id"]).copy()
    assert len(dedup)==144178
    cohorts={"source_all":roster.obs_id,"native_before_trait_screen":native.obs_id,
             "focal_before_observer_dedup":focal.obs_id,"focal_after_observer_dedup":dedup.obs_id}
    counts=[]; totals=[]
    for name,ids in cohorts.items():
        obs=a.loc[ids,"class"]
        ph=lic.loc[lic.obs_id.isin(ids)]
        totals.append({"cohort":name,"observations":len(obs),"photo_records":len(ph),
                       "photo_attribution_present":int(ph.attribution_present.sum()),
                       "photo_attribution_missing":int((~ph.attribution_present).sum()),
                       "observation_conflicts":int(obs.eq("conflicting_source_rows").sum())})
        for unit,v in [("observation",obs),("photo",ph.photo_class)]:
            for key,n in v.value_counts().sort_index().items():
                counts.append(dict(cohort=name,unit=unit,archived_license_category=key,count=int(n)))
    OUT.mkdir(parents=True,exist_ok=True)
    pd.DataFrame(counts).to_csv(OUT/"license_counts.csv",index=False)
    pd.DataFrame(totals).to_csv(OUT/"cohort_totals.csv",index=False)
    (OUT/"receipt.json").write_text(json.dumps(dict(
        status="authenticated_archived_metadata_counts_only",source_metadata_sha256=ORIGINAL_SHA,
        source_authority_zip_sha256=AUTHORITY_ARTIFACT_ZIP_SHA,fields_present=present,
        source_observations=SOURCE_N,source_photo_records=SOURCE_PHOTOS,
        scope="Source and pre-trait-screen cohort counts; not final eligible-head or final trait cohort counts.",
        limitations="Historical archived licence strings, not current permissions; missing/unknown/conflicting not cleared. Observation and photo rights are separate. No record-level IDs, location, attribution strings or photographs exported.",
        no_release_authorization=True),indent=2)+"\n")
    print("Authenticated metadata counts exported; four aggregate cohorts; no individual data.")
if __name__=="__main__":main()
