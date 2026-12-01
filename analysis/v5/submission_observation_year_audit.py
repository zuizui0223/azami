"""Verify the time-period statement from frozen observation records.

Reconstruct Part I and Part II membership, verify archived counts before
export, and summarize only observation years. Do not change data eligibility,
perform temporal tests, or release individual dates/IDs/locations/photos.
"""
import io, json, os
from pathlib import Path
import numpy as np
import pandas as pd
from analysis.v4.native_introduced_opportunity import (
    decrypt_checked, ORIGINAL_SHA, ORIGINAL_SEALED_SHA, ORIGINAL_AAD,
    MEASUREMENT_SHA, MEASUREMENT_SEALED_SHA, MEASUREMENT_AAD,
    source_photos, source_roster, authority_source, angular_cells,
)
from analysis.v4.s1_climate_trait_hypervolume import PHENOTYPE, AXES, geo_aggregate
from analysis.v5.native_pca_env_fullcoverage import apply_original_five_CHELSA
from analysis.v5.native_pca_env import background_mesh
from analysis.v4.native_cached_climate import VARIABLES
from analysis.v5.novel_head_overlap import T, make_cells

ROOT=Path("work/submission")
PRIVATE=ROOT/"private"
OUT=ROOT/"observation_year_audit"
EXPECTED={("Cirsium arvense","native"):(18505,1366),
          ("Cirsium arvense","introduced"):(22269,860),
          ("Cirsium vulgare","native"):(13115,1113),
          ("Cirsium vulgare","introduced"):(25532,1139)}

def summarize(label,frame):
    # Use original observed_on, never upload dates or observational identities.
    assert frame.obs_id.is_unique
    d=pd.to_datetime(frame.observed_on,errors="coerce",format="mixed")
    y=d.dt.year.dropna().astype(int)
    assert len(y)>0
    q=y.quantile([.05,.5,.95],interpolation="nearest")
    return dict(cohort=label,records=len(frame),dated=len(y),
                date_missing_or_unparsed=len(frame)-len(y),
                first_observation_year=int(y.min()),last_observation_year=int(y.max()),
                year_p05=int(q.loc[.05]),median_observation_year=int(q.loc[.5]),
                year_p95=int(q.loc[.95]),unique_years=int(y.nunique()))

def main():
    photos=source_photos(decrypt_checked(
        (PRIVATE/"original-metadata.aesgcm").read_bytes(),os.environ["AZAMI_METADATA_KEY"],
        ORIGINAL_SEALED_SHA,ORIGINAL_SHA,ORIGINAL_AAD))
    # Verify that date is constant across all photos of an observation.
    dates=photos[["obs_id","observed_on"]].drop_duplicates()
    assert dates.obs_id.is_unique,"Conflicting source observation dates"
    auth=authority_source((PRIVATE/"authority350.zip").read_bytes())
    roster=source_roster(photos,auth)
    del photos,dates
    native=roster.loc[roster.native_primary,["obs_id","accepted_key","latitude","longitude","observed_on"]].copy()
    assert len(native)==313350 and native.obs_id.is_unique
    focal=roster.loc[roster.taxon_name.isin(["Cirsium arvense","Cirsium vulgare"]) &
                     roster.eligibility_reason.isin(["include","range_introduced"])].copy()
    focal["range_state"]=np.where(focal.native_primary,"native","introduced")
    assert len(focal)==297622 and focal.obs_id.is_unique and focal.user_id.notna().all()
    del roster
    summaries=[summarize("part1_native_before_trait_climate_screen",native),
               summarize("part2_focal_before_observer_cell_dedup",focal)]
    focal["_cell"]=angular_cells(focal.latitude,focal.longitude)
    focal=focal.sort_values("obs_id").drop_duplicates(["taxon_name","range_state","_cell","user_id"]).copy()
    summaries.append(summarize("part2_observer_cell_deduplicated_before_climate",focal))
    counts=[t.removesuffix("_median")+"_n_usable_heads" for t in T]
    clear=decrypt_checked((PRIVATE/"original-measurements.aesgcm").read_bytes(),
        os.environ["AZAMI_MEASUREMENTS_KEY"],MEASUREMENT_SEALED_SHA,MEASUREMENT_SHA,MEASUREMENT_AAD)
    raw=pd.read_csv(io.BytesIO(clear),usecols=["obs_id",*T,*counts],dtype={"obs_id":str},low_memory=False)
    del clear
    assert raw.obs_id.is_unique and len(raw)==406582
    native=native.merge(raw,on="obs_id",how="left",validate="one_to_one")
    for canonical,trait,count in zip(PHENOTYPE,T,counts,strict=True):
        native[canonical]=native[trait].where(native[count]>0)
    native=native.loc[np.isfinite(native[list(PHENOTYPE)]).all(axis=1)&native[PHENOTYPE[0]].between(0,180)].copy()
    # Use the exact five source-verified original CHELSA layers in both cohorts.
    n=len(native)
    sites=pd.concat([native[["latitude","longitude"]],focal[["latitude","longitude"]]],ignore_index=True)
    sites,_,source_audit=apply_original_five_CHELSA(sites,background_mesh(auth),
        source_meta=Path("analysis/v4/environment_source_metadata.json"),work=PRIVATE/"rasters")
    assert len(sites)==n+len(focal)
    for v in VARIABLES:
        native[v]=sites[v].to_numpy()[:n]
        focal[v]=sites[v].to_numpy()[n:]
    native=native.loc[np.isfinite(native[list(VARIABLES)+list(PHENOTYPE)]).all(axis=1)].copy()
    assert (len(native),native.accepted_key.nunique())==(157822,242),"Part I eligibility count changed"
    summaries.append(summarize("part1_native_complete_five_climate_three_trait",native))
    for deg,nobs,ntaxa,ncells in [(1,153843,63,7117),(5,132998,31,814)]:
        cells,_=geo_aggregate(native,deg,("chelsa_bio04","chelsa_bio15"))
        assert (len(cells),cells.accepted_key.nunique())==(ncells,ntaxa)
        f=native.loc[native.accepted_key.isin(cells.accepted_key)].copy()
        assert len(f)==nobs,"Part I grain count changed"
        summaries.append(summarize(f"part1_eligible_{deg}degree",f))
    focal=focal.loc[np.isfinite(focal[list(VARIABLES)]).all(axis=1)].copy()
    assert len(focal)==144178,"Part II climate count changed"
    summaries.append(summarize("part2_focal_complete_climate",focal))
    focal=focal.drop(columns=[*T,*counts],errors="ignore").merge(raw,on="obs_id",how="left",validate="one_to_one")
    heads=focal.loc[focal[T[0]].between(0,180)].dropna(subset=T).copy()
    assert len(heads)==79421,"Part II complete trait count changed"
    summaries.append(summarize("part2_focal_complete_climate_and_traits",heads))
    for (sp,ra),(nn,nc) in EXPECTED.items():
        f=heads.loc[(heads.taxon_name==sp)&(heads.range_state==ra)].copy()
        assert len(f)==nn and len(make_cells(f,True))==nc,"Part II species/range count changed"
        summaries.append(summarize(sp+"_"+ra+"_complete",f))
    # Combined manuscript time period; cohorts overlap, so count unique IDs once.
    combined=pd.concat([native[["obs_id","observed_on"]],focal[["obs_id","observed_on"]]]).drop_duplicates()
    assert combined.obs_id.is_unique
    summaries.append(summarize("part1_part2_union_complete_sources",combined))
    OUT.mkdir(parents=True,exist_ok=True)
    pd.DataFrame(summaries).to_csv(OUT/"observation_year_summary.csv",index=False)
    (OUT/"audit.json").write_text(json.dumps({"status":"all_cohort_counts_verified",
       "source_metadata_sha256":ORIGINAL_SHA,"measurement_sha256":MEASUREMENT_SHA,
       "year_field":"original observed_on; parsed with pandas mixed format; missing/unparsed retained in denominator",
       "climate_variables":list(VARIABLES),"climate_period":"1981–2010",
       "source_snapshot":"2026-07-03 archive; not an observation date",
       "export":"cohort-level years and counts only; no individual records"},indent=2)+"\n")
    print("All frozen cohort counts verified; only cohort-level year summaries exported.")

if __name__=="__main__":
    main()
