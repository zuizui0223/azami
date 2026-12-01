"""Rasterize actual final Part II sample coordinates, not 5-degree centroids.

The authenticated original data stay in the runner. Retain the established
five-record-per-species/range 5-degree display threshold. Only two transparent,
world-scale raster images and non-spatial counts leave the runner. Do not export
point coordinates, point SVGs, IDs, or individual dates.
"""
import json,os,hashlib
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from analysis.v5.native_pca_env_fullcoverage import prepare_original_wild_sources
from analysis.v4.submission_sampling_coverage import aggregate_panel

ROOT=Path("work/submission")
P=Path("manuscripts/v5_two_part_20261126")
OUT=ROOT/"poster_point_rasters"
SPECIES=("Cirsium arvense","Cirsium vulgare")
EXTENT=(-180,180,-60,85)
WIDTH=720
HEIGHT=290
DPI=200
COLORS={"native":"#17634F","introduced":"#763591"}
EXPECTED={("Cirsium arvense","native"):(30523,30415),
          ("Cirsium arvense","introduced"):(38406,38363),
          ("Cirsium vulgare","native"):(26161,26119),
          ("Cirsium vulgare","introduced"):(49088,49024)}

def main():
    year=pd.read_csv(P/"submission_observation_year_summary_20261201.csv").set_index("cohort")
    assert year.loc["part2_observer_cell_deduplicated_before_climate","records"] == year.loc["part2_focal_complete_climate","records"] == 144178
    frame,_=prepare_original_wild_sources(ROOT/"private/original-metadata.aesgcm",ROOT/"private/authority350.zip",os.environ["AZAMI_METADATA_KEY"])
    assert len(frame)==144178 and frame.obs_id.is_unique
    assert not frame.duplicated(["taxon_name","range_state","_cell","user_id"]).any()
    panel=aggregate_panel(frame,"pooled",taxon_column="taxon_name")
    cols=["lat_bin","lon_bin","records"]
    check=pd.read_csv(P/"v10_validation/figure1_cells_5deg.csv").query("panel=='b'")[cols].sort_values(cols[:2]).reset_index(drop=True)
    got=pd.DataFrame(panel["cells"])[cols].sort_values(cols[:2]).reset_index(drop=True)
    pd.testing.assert_frame_equal(got,check)
    assert panel["total_cells"]==351 and panel["shown_records"]==144002
    OUT.mkdir(parents=True,exist_ok=True)
    records=[]
    for sp in SPECIES:
        fig=plt.figure(figsize=(WIDTH/DPI,HEIGHT/DPI),dpi=DPI)
        fig.patch.set_alpha(0)
        ax=fig.add_axes([0,0,1,1],facecolor="none")
        ax.set_axis_off()
        ax.set_xlim(EXTENT[:2]);ax.set_ylim(EXTENT[2:]);ax.set_aspect("auto")
        for ra in ("native","introduced"):
            f=frame.loc[(frame.taxon_name==sp)&(frame.range_state==ra)].copy()
            n=len(f)
            f["_latbin"]=np.minimum(np.floor((f.latitude+90)/5),35).astype(int)
            f["_lonbin"]=np.minimum(np.floor((f.longitude+180)/5),71).astype(int)
            k=f.groupby(["_latbin","_lonbin"]).obs_id.transform("size")
            f=f.loc[k>=5]
            assert (n,len(f))==EXPECTED[(sp,ra)]
            assert f.longitude.between(EXTENT[0],EXTENT[1]).all() and f.latitude.between(EXTENT[2],EXTENT[3]).all()
            # Each marker receives the actual source longitude/latitude directly.
            # Raster resolution is fixed at 0.5 degrees per pixel; no vector
            # coordinate export, no jitter, no interpolation or 5-degree centres.
            ax.scatter(f.longitude.to_numpy(),f.latitude.to_numpy(),s=.36,
                       marker="o",c=COLORS[ra],alpha=.62,linewidths=0,
                       edgecolors="none",clip_on=True)
            records.append(dict(species=sp,range=ra,total_records=n,plotted_records=len(f),suppressed_records=n-len(f)))
        target=OUT/(sp.split()[-1]+"_points.png")
        fig.savefig(target,dpi=DPI,transparent=True,pad_inches=0)
        plt.close(fig)
        from PIL import Image
        with Image.open(target) as im:
            assert im.size==(WIDTH,HEIGHT) and im.mode=="RGBA"
            assert np.asarray(im)[:,:,3].max()>0
    assert sum(r["plotted_records"] for r in records)==143921
    pd.DataFrame(records).to_csv(OUT/"point_render_counts.csv",index=False)
    files={p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in OUT.iterdir()}
    (OUT/"receipt.json").write_text(json.dumps(dict(
        status="verified",cohort_total=144178,plotted_records=143921,
        pooled_reference_cells_verified=267,minimum_records_per_species_range_5degree_cell=5,
        data="source coordinate scatter; no centroid replacement or artificial points",
        extent=EXTENT,width=WIDTH,height=HEIGHT,colors=COLORS,
        authority_zip_sha256="ec0e3b67c2fb81d4d1dd8a9215585e4523abcbf8085959854ec80dc826a56ca1",
        source_metadata_sha256="2f216652602a0b3c42b64780d9b31a3ecb2e7fc1300b28b303e8c369b31884ae",
        files=files),indent=2)+"\n")
    print("Verified frozen cohort; 143921 actual observations rasterized; no point records exported.")

if __name__=="__main__":
    main()
