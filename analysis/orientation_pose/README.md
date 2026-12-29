# Supervised organ-landmark orientation pilot (2026-12-29)

Experimental branch only; not a replacement for main's orientation trait. The reference is a visually annotated **image-plane directed angle**, not gravity-referenced 3D orientation.

## Fixed data and model
- New CC BY iNaturalist roster: 108 photographs; 60 manually localizable, 47 training and 13 held out by a preassigned within-stratum split. Add 21 development photographs from the previous anatomy pilot to training only, total 68 (60 axis labels, 39 junction labels). Original 30-photo historical challenge is not trained on.
- Subsequent confirmation roster: 37 previously unused photographs, 20 localizable, including 15 with reference axes. Freeze weights and the junction/coherence rule before sampling/scoring this set. No retraining. Observation IDs are disjoint between data partitions. General + targeted pendulous-taxon strata are exploratory, not population-representative.
- Keypoints: basal involucre attachment, crown center, corolla–involucre junction; missing landmarks excluded from heatmap loss. ImageNet ResNet18 frozen spatial encoder, small heatmap decoder, visibility and 3-class view heads. Full-angle rotation, flip and color augmentation, fixed seed 20261229, 20 epochs. Single visual annotator, manually localized head boxes.
- Compare with central-foreground PCA plus a separately reconstructed legacy production gate, not the full original YOLO detection pipeline.
- Angle is directed from base to crown (0° = image-up, 180° = image-down); absolute angle errors. Compare common-case paired errors with a photo-level bootstrap, not independent synthetic replicates.

## Results (unrotated)
| set | reference axes | PCA n/median abs error | learned base→crown n/median abs error |
|---|---:|---:|---:|
| historical challenge | 26 | 23 / 26.99° | 26 / 11.58° |
| new held-out | 9 | 7 / 17.25° | 9 / 8.08° |
| subsequent confirmation | 15 | 10 / 10.31° | 15 / 7.22° |

Output availability is not measurement validity: the initial view/visibility gate accepted all nonreference originals. The new held-out set has two >90° learned errors. 
Exploratory historical challenge junction→crown median 10.18° (n=26). Freeze rule: choose junction→crown if the two landmark axes differ by ≤30° and view argmax is not frontal_or_uncertain. On independent confirmation this coherent junction rule retained 8/15 referenceable photographs (median 5.53°) and admitted 1/5 nonreferenceable photographs. Coherent base→crown on the same 8 median 2.50°; the junction rule is not established as superior. 
Known added synthetic roll (±15°, ±30°) on real photographs: historical challenge learned base model raw 27.40° to known-corrected 12.50°; confirmation raw 25.15° to corrected 9.85°. On 49 matched rotated confirmation cases, known-corrected PCA median 31.50° versus learned junction axis 10.58° (source-photo bootstrap mean difference −26.72°, 95% CI −48.79 to −4.84). These are **known artificially added rotations**; absolute camera roll, pitch, azimuth and true gravitational orientation have not been recovered. View classes remain underpowered, especially oblique.
No significance-based trait-method selection, global ecological reanalysis, or main changes.

## Reproduction
Run from repository root with Python, NumPy, PIL, OpenCV, PyTorch 2.8 and torchvision 0.23. New and confirmation manifests contain licensed source URLs, credits, SHA256 hashes, annotations and frozen partitions; download each URL unchanged to `pose_data/images/<photo_id>.jpg` and `pose_confirm/images/<photo_id>.jpg`, respectively. Prior development and challenge caches are specified in the existing anatomy and orientation benchmark plus train_eval.py. Each image is checked by SHA256 before use. The original ImageNet weights are needed only for training. 
1. `python analysis/orientation_pose/smoke_test.py`
2. `python analysis/orientation_pose/train_eval.py --epochs 20` (or `--eval-only` with exported checkpoint)
3. `python analysis/orientation_pose/summarize.py`; `python analysis/orientation_pose/ablation.py`
4. `python analysis/orientation_pose/confirmation.py`
5. `python analysis/orientation_pose/review.py`
Exported checkpoint (separate artifact) SHA256: b556076d787f06b2d9d82e0488f5583e64ced0b93a9f8fdcc868ee48062ebec0. JSON results contain originals and synthetic rotations. Review overlays preserve photo credits.
