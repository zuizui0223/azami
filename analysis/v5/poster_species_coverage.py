"""Export coarse observed coverage for the exact final Part II cohort.

Use the same immutable metadata/authority and deduplication as the completed
observation-year audit. That audit independently verified zero exclusions by
the five finite climate axes after deduplication (144178 -> 144178).
Validate the pooled map against all 267 already archived 5-degree cells.
Release only per-species/range grid counts where >=5 records, never raw points.
No new ecological model or change to the source cohort.
"""
from pathlib import Path
import os,json
import numpy as np
import pandas as pd
from analysis.v5.native_pca_env_fullcoverage import prepare_original_wild_sources
from analysis.v4.submission_sampling_coverage import aggregate_panel
P=Path("manuscripts/v5_two_part_20261126")
ROOT=Path("work/submission")
OUT=ROOT/"poster_species_maps"
def main():
    year=pd.read_csv(P/"submission_observation_year_summary_20261201.csv").set_index("cohort")
    assert year.loc["part2_observer_cell_deduplicated_before_climate","records"] == year.loc["part2_focal_complete_climate","records"] == 144178
    frame,auth=prepare_original_wild_sources(ROOT/"private/original-metadata.aesgcm",ROOT/"private/authority350.zip",os.environ["AZAMI_METADATA_KEY"])
    assert len(frame)==144178 and frame.obs_id.is_unique
    assert not frame.duplicated(["taxon_name","range_state","_cell","user_id"]).any()
    panel=aggregate_panel(frame,"pooled",taxon_column="taxon_name")
    check=pd.read_csv(P/"v10_validation/figure1_cells_5deg.csv").query("panel=='b'")[["lat_bin","lon_bin","records"]].sort_values(["lat_bin","lon_bin"]).reset_index(drop=True)
    got=pd.DataFrame(panel["cells"])[["lat_bin","lon_bin","records"]].sort_values(["lat_bin","lon_bin"]).reset_index(drop=True)
    pd.testing.assert_frame_equal(got,check)
    assert panel["total_cells"]==351 and panel["shown_records"]==144002 and panel["suppressed_records"]==176
    rows=[]; summary=[]
    for (sp,ra),f in frame.groupby(["taxon_name","range_state"],sort=True):
        q=aggregate_panel(f,sp+"_"+ra,taxon_column="taxon_name")
        summary.append({"species":sp,"range":ra,**{k:v for k,v in q.items() if k not in ("cells","panel")}})
        rows.extend({"species":sp,"range":ra,**{k:x[k] for k in ("lat_bin","lon_bin","records")}} for x in q["cells"])
    assert len(summary)==4 and sum(x["total_records"] for x in summary)==144178
    out=pd.DataFrame(rows)
    assert out.records.min()>=5 and not out.duplicated(["species","range","lat_bin","lon_bin"]).any()
    OUT.mkdir(parents=True,exist_ok=True)
    out.to_csv(OUT/"focal_species_coverage_5deg.csv",index=False)
    pd.DataFrame(summary).to_csv(OUT/"focal_species_coverage_summary.csv",index=False)
    (OUT/"receipt.json").write_text(json.dumps({"status":"verified","source_metadata_sha256":"2f216652602a0b3c42b64780d9b31a3ecb2e7fc1300b28b303e8c369b31884ae","authority_zip_sha256":"ec0e3b67c2fb81d4d1dd8a9215585e4523abcbf8085959854ec80dc826a56ca1","pooled_reference_cells_verified":267,"cohort_total":144178,"display_cell_degrees":5,"minimum_records_per_species_range_cell":5,"climate_completeness_source":"submission_observation_year_summary_20261201.csv (verified original five-axis completeness 144178/144178)"},indent=2)+"\n")
    print("Verified all 267 pooled counts; exported species/range aggregates only.")
if __name__=="__main__":
    main()
