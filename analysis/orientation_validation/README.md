# Cirsium orientation: real-photo organ-axis, view and roll benchmark (2026-12-29)

Development/validation only; **do not update current main, F1 or R1–R3**. Current main's original orientation is retained.

## Design
- Reuse all 22 CC BY originals with independently authored approximate head-axis references from `../outline_ecology/anatomy_v2_independent/manifest.json` (21 referenceable), SHA-256 verified. These are developmental for the new method.
- Freeze the candidate `axis.py` (SHA-256 1ed7d1b3a11d93e9510a24f3dd71e7fa431054ba13ead1b93a11ae2c64656d66) before viewing fresh flowering photographs: iNaturalist API research-grade Cirsium, photo_license=cc-by, flowering annotation 12:13, random order, first 36 usable Cirsium taxon/CC BY entries excluding old IDs. Roster fixed by `fresh_manifest.json`; all 36 originals received and hashed, 30 localized manually, 26 assigned approximate visible anatomical reference axes, 4 without reference, 6 excluded for stage/visibility/size. Single visual annotator (assistant), no independent second annotator or physical inclinometer. Reference positions were recorded before fresh predictions. Localized boxes are manual, not YOLO validation; crop margins match historical 12% replay. The exact production confidence/mirror gate is reconstructed on common boxes with 60%-padded context, **not an exact archive replay**.
- Compare historical audit's signed PCA, reconstructed production gate, old two-region anatomy, new robust anatomical landmark (median corolla centre to proximal 20% involucre median), organ-photometric consensus, side-view assessability proxy, known relative roll and background line hypothesis. No climate outcomes or p-values used. Original and ±15°, ±30° clockwise rotations of actual photos; original projected axis is the target after correcting injected relative rotation. Re-extract crops/boxes after rotation, avoiding privileged reference use. The relative known-roll test is not evidence of recovering unknown natural camera pose. Pitch and azimuth are not measured.
- View proxy uses visible predicted base fraction and longitudinal separation relative to crown width, plus a roundness caution. Background roll candidate uses masked Hough line evidence in both orthogonal directions and a fourth-harmonic concentration; it is not verified gravity. Plant stems do not establish true vertical. Abstain unless an independently certified gravity direction or known relative rotation is available.
- Both median and mean absolute angle error, coverage, paired common-photo comparisons and source-photo-clustered bootstrap of mean differences. Rotations of the same photo are not independent. The 260 actual/rotated measurements (52 source photos) include 235 referenceable cases, of which 47 are original images. These are projected 0–180° errors, not 3D posture errors.

## Results: original images
| Measure | Old reference set (n/21; median absolute error) | Fresh set (n/26; median absolute error) |
|---|---:|---:|
| Historical audit PCA | 18; 4.83° | 23; 26.99° |
| Reconstructed production gate | 20; 8.44° | 21; 25.58° |
| Prior anatomy v2 | 21; 12.15° | 25; 24.82° |
| Anatomical landmarks alone | 21; 21.91° | 26; 23.21° |
| Organ/photometric consensus | 12; 8.47° | 14; 51.26° |
| Consensus + view filter | 5; 7.29° | 5; 5.44° |

Selection changes the denominator. On 23 common fresh photos anatomical landmark error 22.94° vs PCA 26.99°, mean paired difference -3.63° (photo bootstrap 95% [-31.04,25.29]); no demonstrated general improvement. On 4 common fresh photos the full view-gated candidate 3.82° vs PCA 16.88°, mean difference -1.82° [-18.24,13.40]; very low coverage and uncertainty. Gated fresh mean error 37.23° because one severe sign error remains (photo 6: reference 2.10°, consensus 126.12°). Visual side label: 6/20 classified side-supported; 4/6 oblique and 1/3 frontal also classified side-supported; one uncertain photo also received side-supported. This is not a reliable view classifier.

## Known relative roll on real photographs (not absolute gravity)
| Dataset | Same cases | Median without roll correction | With known roll |
|---|---:|---:|---:|
| Old set: organ + view gate | 35 from 12 photos | 20.19° | 4.47° |
| Fresh set: organ + view gate | 29 from 13 photos | 31.20° | 8.67° |
| Fresh set: audit PCA | 88 from 26 photos | 31.73° | 28.92° |

On fresh 29 organ cases, the mean photo-weighted error reduction is 16.41° (95% bootstrap 8.89–22.81°). On the 27 cases where both roll-corrected methods produce answers, median error is 23.24° PCA vs 8.67° organ, but mean photo-weighted difference -12.35° [-38.03,15.87]; cannot establish superiority. Natural-background roll hypothesis was available on 2/22 old original photos and **0/30 fresh original photos**; no independent reference confirms either old estimate. It cannot be used as a global correction.

## Interpretation
PCA can select the transverse crown axis in wide heads (fresh #14 visual reference 0°, PCA 93.12°, organ landmarks 12.41°) and can reverse true presentation sign (#22 142.37°, PCA 6.26°, raw landmarks 150.26°). Organ landmarks improve these examples but current colour/profile split is unreliable on frontal/crowded heads and can fail on pale or uniform organs. The new thresholds and background line heuristic are not production-ready. A supervised crown-centre and involucre-attachment keypoint model and explicitly labeled viewing/occlusion categories are the logical next step, tested on a separate source-photo holdout. Existing fixed main measurements remain unchanged.

## Reproduce
Python 3.12, numpy 2.3.5, OpenCV 5.1.0.95, Pillow 13.0.0, pandas, requests, cryptography. Download the original medium URLs in the two manifests to directories `photos` and `flower` as <photo_id>.jpg; SHA-256 is checked at runtime. No original photographs are redistributed by the source manifest. CC BY credit and source URLs are preserved in the manifests and in the optional review sheets (all photos annotated and cropped). Run:

```bash
python analysis/orientation_validation/run.py analysis/outline_ecology/anatomy_v2_independent/manifest.json photos analysis/orientation_validation/development_results.json --roll
python analysis/orientation_validation/run.py analysis/orientation_validation/fresh_manifest.json flower analysis/orientation_validation/fresh_results.json --roll
python analysis/orientation_validation/summarize.py analysis/orientation_validation
python analysis/orientation_validation/review.py
```

The source photo audit outputs are recorded in results files with public CC BY IDs only. No protected archive data are included. The background Hough routine encountered a zero-length-line numerical warning in the fresh run; its resulting hypothesis was rejected by the orthogonal support gate. No scores were imputed. 
