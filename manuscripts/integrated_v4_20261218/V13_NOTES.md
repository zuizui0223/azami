# v13 | From detector checkpoint to observation medians

[Original screening workflow](https://github.com/zuizui0223/azami/blob/0b20fa8e492db5967e1d143592eb92cf451cb560/.github/workflows/ch1-one-off-exhaustive-full-20260711.yml#L66-L88) and [recovery workflow](https://github.com/zuizui0223/azami/blob/0397943e9339b23feb176beb6f117ee6530ff2f8/.github/workflows/ch1-one-off-exhaustive-merge-only-20260712.yml#L96-L115) both specify detector package 8076736948. Run 29141810064 supplied the source batches. Run 29216617585 recovered batches 2, 3 and 4 and merged the archive. Scripts 07, 18, 52, 56, 72 and 73 match across both historical commits.

## Archived detector

The original ZIP and the uncompressed recovery/model/weights/best.pt match the [catalog](https://github.com/zuizui0223/azami/blob/5057cb230e947c028028df006061c314b351cc6d/legacy/v3/reproducibility/actions_artifact_catalog.json). The checkpoint was hashed as bytes without deserialization. We read open_vocab_proposal_provenance.json, bootstrap_dataset_provenance.json, bootstrap_dataset_manifest.csv, bootstrap_training_provenance.json and diagnostics/args.yaml. The training record labels the model provisional and cautions against biological inference from the detector. The detector localized candidate regions only. Its pseudo-label validation does not establish accuracy against independent human annotations.

## Code at the merge commit

- [25_build_bootstrap_yolo_dataset.py](https://github.com/zuizui0223/azami/blob/0397943e9339b23feb176beb6f117ee6530ff2f8/ch1_global/v2/25_build_bootstrap_yolo_dataset.py#L75) — Score filter and per-image cap.
- [72_run_exhaustive_continuous_trait_shard.sh](https://github.com/zuizui0223/azami/blob/0397943e9339b23feb176beb6f117ee6530ff2f8/ch1_global/v2/72_run_exhaustive_continuous_trait_shard.sh#L129) — Detector call and separate quality floors through line 199.
- [07_screen_downloaded_images_with_yolo.py](https://github.com/zuizui0223/azami/blob/0397943e9339b23feb176beb6f117ee6530ff2f8/ch1_global/v2/07_screen_downloaded_images_with_yolo.py#L212) — Up to 16 paths per call, CPU, confidence 0.25. No explicit imgsz or IoU override. The training version 8.4.87 cannot be assumed for screening. Historical job logs expired.
- [18_build_head_context_crops.py](https://github.com/zuizui0223/azami/blob/0397943e9339b23feb176beb6f117ee6530ff2f8/ch1_global/v2/18_build_head_context_crops.py#L61) — Context padding relative to box width and height, clipped at image edges.
- [56_run_primary_traits_continuous_v2.py](https://github.com/zuizui0223/azami/blob/0397943e9339b23feb176beb6f117ee6530ff2f8/ch1_global/v2/56_run_primary_traits_continuous_v2.py#L1) — Replacement routines for chroma and image-referenced angle.
- [52_measure_primary_traits_continuous.py](https://github.com/zuizui0223/azami/blob/0397943e9339b23feb176beb6f117ee6530ff2f8/ch1_global/v2/52_measure_primary_traits_continuous.py#L1) — Reflection, outline and per-domain eligibility.
- [73_merge_exhaustive_continuous_shards.py](https://github.com/zuizui0223/azami/blob/0397943e9339b23feb176beb6f117ee6530ff2f8/ch1_global/v2/73_merge_exhaustive_continuous_shards.py#L164) — Lines 59–90 define usable head medians. Lines 164–166 call the same function on head rows independently by photo_id and obs_id. The earlier 53 script in the v12 notes is not the final all-photo aggregation.

## Verification

With Python 3.11 or later, pandas and NumPy, run `python audit13.py detector.zip merged.zip > audit13.json` on authorized copies of artifacts 8076736948 and 8269246732. All 20 merged-source parts and both complete archives passed SHA-256 checks. Only aggregate results are included. Reconstructing the three traits across all detector-positive observations reproduced stored counts, missingness and medians (absolute tolerance 1e-10). The alternative aggregation is a diagnostic, not a refit of the ecological models.

Run `python v13.py`, `soffice --headless --convert-to pdf Cirsium_integrated_v13.docx` and `python check13.py` in this directory. The v12 Word file, references12.psv and audit13.json are required. No images were reprocessed. No raw observation files or model binaries are part of this change.

