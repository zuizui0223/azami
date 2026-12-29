# R2 original measurement vs four measurement combinations — 1° only

User requested 1° only. The already-started run also computed 5°, but that grain is not used in this comparison or decision. Historical native source, all-three-trait validity, geographic aggregation, model, predictors, random seeds and support thresholds are unchanged. Only selected measurement fields and their eligibility flags differ. Orientation and all nonmeasurement fields are unchanged.

Run https://github.com/zuizui0223/azami/actions/runs/52429900111 completed successfully. Artifact 18107231167 SHA256 71222c42e3e51e93a473beea4ac40f26c22a0cffd7938e749effc2c1cfd94f40 verified. At 1° all 12 covariance fits converged, all 60 coefficients retained. Old and both-updated endpoints reproduce prior complete-case run. Three fits have one boundary parameter each (see diagnostics).

## 1° support and main estimates

| Configuration | Records after gate | Taxa | Cells | Angle × rain β (p) | Chroma × rain seasonality β (p; Holm) |
|---|---:|---:|---:|---:|---:|
| Original |153843|63|7117| .11706 (.04119) | .20594 (.00051; .00761) |
| Chroma only |146866|62|7043| .11264 (.06404) | .16533 (.00558; .08373) |
| Outline only |150804|62|7102| .10697 (.07574) | .21489 (.00052; .00780) |
| Both updated |154462|63|7139| .04564 (.43560) | .11831 (.04729; .70937) |

Note: original annual rain × angle was pointwise significant only (Holm .53553). Single updates retain a similar angle coefficient but not nominal significance; combined update markedly lowers it. Full support changes because eligibility is jointly required, not because angle measurements change. Before regional gate, 149022 observations are shared by all four configurations; counts gained vs original are 1662 chroma-only, 5116 outline-only, and 9585 both; lost 8753, 8117, 8800 respectively. The reduction under both updates exceeds the sum of individual coefficient changes, a descriptive non-additivity of support/model recomputation, not a biological interaction. Only the original and outline-only configurations retain Holm significance for chroma × precipitation seasonality at 1°. This is not a criterion for choosing a measurement method.

## Measurement agreement on identical 1° cells (7,028 pairs)
| Trait | Pearson | Spearman | Median absolute shift |
|---|---:|---:|---:|
| Angle | 1.0000 | 1.0000 | 0 |
| Chroma | .9116 | .9104 | 2.2185 C* |
| Outline | .1386 | .1289 | .2471 ratio |

On 149022 identical observations, Pearson correlation is .8879 for chroma and .1459 for outline. Outline old vs new rank ordering changes markedly; this is agreement, not validation against truth. On the common cell set the outline median increases from 1.0161 to 1.2629; the new measurement changes both dispersion and geometry. Manual or independent reference masks/landmarks and a prespecified accuracy metric are needed to choose between measurement methods. Do not retain old or select a single-update method just to preserve significance. No update to main/manuscript or permanent measurement adoption.
