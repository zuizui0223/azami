# Independent multiview / gravity-cue audit (2026-12-29)

Continuation of the supervised organ-axis pilot. **Experimental branch; no changes to main, R1–R3, or the production measurement method.**

## Design
- Prior landmark checkpoint frozen SHA256 b556076d787f06b2d9d82e0488f5583e64ced0b93a9f8fdcc868ee48062ebec0.
- New classifiers trained only on the previous 47 localized training images: four right-angle rotations averaged over fixed pretrained ImageNet ResNet18 layer3/4 pooled features, class-balanced logistic regressions, C=0.01. Multiclass view label and separate binary assessability label. Binary score ≥0.5 and base→crown / junction→crown directional agreement ≤30° gate the original base→crown prediction. No threshold selection on new evaluation. View-model SHA256 366d46db9b45a0b052738c01fee8c2524447f427ea9204063a1de9eda4bd6c2f. Training visibility labels: 39 with manual axis, 8 without; classes side 29, oblique 11, frontal/uncertain 7.
- Fresh fixed roster A: all 27 previously unused multi-photo observations in saved API rosters, first three CC BY photos, 70 photos. Roster B: first 12 unused eligible observations from a separate flowering-annotated search page 3, 31 photos. Source names are retained as provided, including synonyms; these convenience strata are not a random population sample. The model was frozen before visual inspection and annotation. 101 total, 46 localized, 33 referenceable projected axes and 13 without reference; 55 not localized (no suitable open head / visibility / distance). 26 observations represented in localized set. Single visual annotator, not calibrated gravity; manually localized head boxes. Some flowers are handled, not suitable for biological posture comparisons. 
- Old held-out and confirmation remain secondary evaluation, not training. Separate observation IDs asserted. Cluster bootstrap by observation, not treating rotated cases or multiview images as independent.
- Original-image reference angle is directed inclination from image-up (0° up, 180° down), NOT 3D gravity angle. Paired comparisons are on intersection only.

## Results
| Original photos (fresh pooled) | n of 33 referenceable | median error | mean error | >90° errors | admitted without reference (13) |
|---|---:|---:|---:|---:|---:|
| legacy PCA | 31 | 10.61 | 19.63 | 2 | 10 |
| ungated learned basal axis | 33 | 8.77 | 14.66 | 1 | 13 |
| old coherence gate | 27 | 7.70 | 9.48 | 0 | 4 |
| new binary visibility | 32 | 8.24 | 10.77 | 0 | 7 |
| new binary visibility + coherence | 27 | 7.70 | 9.48 | 0 | 2 |

View accuracy 67.4%→69.6%; macro recall 44.2%→58.6%; old→new side 28/28→24/28, oblique 1/8→4/8, frontal/uncertain 2/10→4/10. New binary/coherence gate retains the same 27 referenceable photos as prior coherence in fresh sets, rejects two more nonreference photos. New gate vs legacy (common original n=25, 18 observations) photo-error medians 10.33→7.70°, observation-weighted mean difference −12.85° [95% bootstrap −28.26, −1.11]. Ungated pose vs PCA common n=31 mean difference −5.70° [−23.38,13.94]; not established as generally superior. New gate retains 27/33, excludes 11/13 nonreference. Rotated stress test ±30° uses known added roll, not inferred roll; common n=47 variants from 20 observations, legacy known-corrected median 22.60° vs new gate median 6.98°, mean diff −26.12° [−39.23,−14.94]. 
Likely same natural head subset: 9 photo pairs from 5 observations with both reference axes, uncertain identity. Median error in predicting change in projected inclination: legacy 6.00° (8), pose 10.20° (9), new gate 9.35° (8). No evidence that repeated-view agreement improves. Different projections need not agree even with unchanged 3D head. Do not interpret as repeatability of true gravity inclination.

## Gravity audit
304 unique numeric photo files in thumbnail caches (excluded four contact-sheet JPGs), none had EXIF tags or searched gravity/attitude markers. 27 original image headers (first 256 KiB of image per original fixed multiview observation) parsed; no EXIF / searched roll/pitch markers. The header audit cannot exclude arbitrary metadata elsewhere in full files. GPS heading or EXIF display orientation do not establish roll/pitch.
Visual context screen identified two clearly visible sea-horizon cue photos (same observation 174468363), both ineligible as open-flower targets. Human nominates horizon ROI; Hough/consensus fits line. Original visual horizon angles +2.56, −0.34°; fitted +2.35, −0.37°. Applied artificial roll ±15/30 plus original, 7/10 outputs median horizon discrepancy 1.97°; three abstentions, one ~9.52° error. Prototype developed on these two non-independent photos; no calibrated truth, no proof of automatic horizon detection or improvement in actual open-head angle from natural-camera correction. Never use plant stems, coastline, sloping fences, railway tracks, local terrain or scene horizontal lines as known gravity. No true pitch or camera azimuth recovery; unknown depth and foreshortening prevent a 3D head-axis reconstruction from a single uncalibrated image. Keep photo-plane trait explicitly defined, not silently gravity-corrected. 
## Reproducibility
Manifests specify source links/licenses/hash, annotations and split; download unchanged to pose_multiview/images/<photo_id>.jpg. Prior data and checkpoint needed as specified in orientation_pose README. The source query and filtered flowering API metadata are in flowering_source.json; older API rosters used only in roster building are not required to reproduce frozen-manifest evaluation. 
- Frozen data annotations: annotation.txt, flowering_annotation.txt, parse_annotations.py; built rosters, manifests included.
- view_gate.py trains only previous 47 examples; view_model.json has scaler and logistic coefficients, no executable pickle.
- evaluate.py runs original and rotated cases, checks cross-split observation IDs, outputs detailed results and summary.
- exif_audit.py checks available caches and original header per roster; use --reuse-originals only with the saved audit.
- horizon.py produces conditional roll controls; review.py generates all 46 photo overlay panels and two horizon controls with photo attribution.
The first flowering annotation draft had an out-of-image bounding box on ordinal 100; bounds assertion detected it and it was visually corrected before running the full evaluation. No production significance-based selection.
