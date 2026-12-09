"""Recover exact native source inputs using the authenticated observation-year audit route.

This does not assert byte identity with the unavailable old decoded S1 archive.
Only the count checks and subsequent independent frozen-result comparison can
establish numerical equivalence. Raw data and processed cell matrices remain private.
"""
import io,json,os
from pathlib import Path
import numpy as np
import pandas as pd
from analysis.v4.native_introduced_opportunity import (
    decrypt_checked, ORIGINAL_SHA, ORIGINAL_SEALED_SHA, ORIGINAL_AAD,
    MEASUREMENT_SHA, MEASUREMENT_SEALED_SHA, MEASUREMENT_AAD,
    source_photos,source_roster,authority_source,
)
from analysis.v4.s1_climate_trait_hypervolume import PHENOTYPE
from analysis.v5.native_pca_env_fullcoverage import apply_original_five_CHELSA
from analysis.v5.native_pca_env import background_mesh
from analysis.v4.native_cached_climate import VARIABLES
from analysis.v5.novel_head_overlap import T
from analysis.v5.v143_part1_processed_inputs import prepare_frame

PRIVATE=Path("work/submission/private")
OUT=Path("work/v143_part1_private_inputs")
def main(block_output=None, design_output=None, single_scale_output=None, adaptive_output=None,bridge_output=None,replicated_output=None):
    assert replicated_output is None or all(v is None for v in (block_output,design_output,single_scale_output,adaptive_output,bridge_output))
    assert bridge_output is None or adaptive_output is not None
    photos=source_photos(decrypt_checked(
        (PRIVATE/"original-metadata.aesgcm").read_bytes(),os.environ["AZAMI_METADATA_KEY"],
        ORIGINAL_SEALED_SHA,ORIGINAL_SHA,ORIGINAL_AAD))
    auth=authority_source((PRIVATE/"authority350.zip").read_bytes())
    roster=source_roster(photos,auth)
    del photos
    native=roster.loc[roster.native_primary,["obs_id","accepted_key","latitude","longitude"]].copy()
    assert len(native)==313350 and native.obs_id.is_unique
    if design_output is not None or single_scale_output is not None or adaptive_output is not None:
        # Retain only private authority names, for explicit historical section mapping.
        names=roster.loc[roster.native_primary,["accepted_key","accepted_name"]].drop_duplicates()
    if single_scale_output is not None or adaptive_output is not None or replicated_output is not None:
        native["user_id"]=roster.loc[roster.native_primary,"user_id"].to_numpy()
    del roster
    counts=[t.removesuffix("_median")+"_n_usable_heads" for t in T]
    clear=decrypt_checked((PRIVATE/"original-measurements.aesgcm").read_bytes(),
        os.environ["AZAMI_MEASUREMENTS_KEY"],MEASUREMENT_SEALED_SHA,MEASUREMENT_SHA,MEASUREMENT_AAD)
    raw=pd.read_csv(io.BytesIO(clear),usecols=["obs_id",*T,*counts],dtype={"obs_id":str},low_memory=False)
    del clear
    assert raw.obs_id.is_unique and len(raw)==406582
    native=native.merge(raw,on="obs_id",how="left",validate="one_to_one")
    del raw
    for canonical,trait,count in zip(PHENOTYPE,T,counts,strict=True):
        native[canonical]=native[trait].where(native[count]>0)
    native=native.loc[np.isfinite(native[list(PHENOTYPE)]).all(axis=1)&native[PHENOTYPE[0]].between(0,180)].copy()
    sites,_,source_audit=apply_original_five_CHELSA(
        native[["latitude","longitude"]].reset_index(drop=True),background_mesh(auth),
        source_meta=Path("analysis/v4/environment_source_metadata.json"),work=PRIVATE/"rasters")
    assert len(sites)==len(native)
    for v in VARIABLES:native[v]=sites[v].to_numpy()
    native=native.loc[np.isfinite(native[list(VARIABLES)+list(PHENOTYPE)]).all(axis=1)].copy()
    assert (len(native),native.accepted_key.nunique())==(157822,242)
    if replicated_output is not None:
        from analysis.v5.v143_observer_replicated_r2 import evaluate
        evaluate(native,replicated_output)
    elif adaptive_output is None:
        prepare_frame(native,OUT,block_output=block_output)
    else:
        assert block_output is None and design_output is None and single_scale_output is None
        from analysis.v5.v143_adaptive_regions import evaluate
        evaluate(native,names,adaptive_output,PRIVATE/"adaptive_regions.csv",bridge_output=bridge_output)
    if design_output is not None:
        from analysis.v5.v143_equalarea_taxonomy import evaluate
        evaluate(native,names,design_output)
    if single_scale_output is not None:
        from analysis.v5.v143_single_spatial_support import evaluate
        evaluate(native,names,single_scale_output)
    receipt={"status":"authenticated_source_recovery_and_counts_verified",
        "original_metadata_sha256":ORIGINAL_SHA,"original_measurements_sha256":MEASUREMENT_SHA,
        "native_before_screen":313350,"eligible_records":len(native),"eligible_taxa":int(native.accepted_key.nunique()),
        "five_original_climate_layers":list(VARIABLES),
        "route":"same pinned source reconstruction as submission_observation_year_audit.py",
        "archival_decoded_byte_identity_claimed":False,
        "raw_or_processed_cell_records_exported":False,
        "numerical_equivalence_requires_separate_replay_comparison":True}
    Path("work/v143_part1_source_receipt.json").write_text(json.dumps(receipt,indent=2)+"\n")
    print("Native eligible source and processed matrix count gates passed.",flush=True)
if __name__=="__main__":
    import argparse
    p=argparse.ArgumentParser()
    p.add_argument("--block-output",type=Path)
    p.add_argument("--design-output",type=Path)
    p.add_argument('--single-scale-output',type=Path)
    p.add_argument('--adaptive-output',type=Path)
    p.add_argument('--bridge-output',type=Path)
    p.add_argument('--replicated-output',type=Path)
    a=p.parse_args()
    main(a.block_output,a.design_output,a.single_scale_output,a.adaptive_output,a.bridge_output,a.replicated_output)
