# R2 probability-mass interpretation and measurement check — 2026-12-09 JST

Read-only calculation from independently verified aggregate ZIP azami_PR200_R2_verified_results.zip (106666 bytes; SHA256 9c9648bb7a8e6e0be8bcae723d2b0fb99708b33c5a6f213088ceca34d46ccb1b, CRC passes again). No new model fit or selected inference family. For each of the 60 trait × weight × climate × hierarchy rows, transform the two existing native q20/q80 exceedance derivatives d20,d80 into three mutually exclusive state-mass derivatives: low (<q20) = -d20; middle (q20 <= trait < q80) = d20-d80; high (>=q80) = d80. All 60 sums are zero to 1e-12. Ties at boundaries follow the original >= convention. These are derivative units, not finite one-SD changes or observed temporal transitions.

Examples in probability points per native climate SD (equal-taxon evaluation):
| Trait / axis / level | Low | Middle | High |
|---|---:|---:|---:|
| angle / annual rain / within | -1.454 | +0.266 | +1.188 |
| angle / annual rain / among | -2.123 | -0.325 | +2.448 |
| chroma / radiation / within | -1.210 | +2.587 | -1.377 |
| chroma / radiation / among | +3.297 | +5.493 | -8.791 |
| chroma / annual rain / among | +0.094 | +5.669 | -5.763 |
| outline / temperature seasonality / within | -1.703 | -0.922 | +2.625 |
| outline / temperature seasonality / among | -0.330 | -0.733 | +1.064 |

For low and high use the existing conditional q20/q80 envelope (negate/reverse q20 limits). For the middle use only the conservative algebraic image of the original simultaneous descriptive envelope: [L20-U80, U20-L80]. Do not combine marginal pointwise intervals as though independent. In equal-taxon radiation/chroma among, middle +5.493 [2.338,8.648]; within +2.587 [-0.646,5.821]. In record-weighted radiation/chroma among the middle envelope crosses zero [-4.196,14.762]. Thus within-tail redistribution is a candidate, not a demonstrated contraction; among low/high gradients retain direction under both weights. Full model-refit and shared-replicate uncertainty pending run 48258202987. Existing predictive non-support and matched direct-comparison nulls unchanged. Part II and main unchanged.

## Critical existing measurement limitation

The source `analysis/v4/s1_climate_trait_hypervolume.py` identifies all three photographic endpoints exactly: orientation_image_vertical_angle, corolla_lab_chroma, capitulum_outline_aspect_ratio. Do not relabel the last as an anatomically calibrated capitulum or involucre shape. The archived measurement code `legacy/ch1_global/v2/52_measure_primary_traits_continuous.py` rotates a mask with 90-angle, then takes its bounding-box height/width. The existing November 9 audit `analysis/v5/results/thermal_outline/RESULTS_JA.md` and `ellipse_rotation_check.csv` explicitly establish in-plane rotation sensitivity of the archived aspect calculation: same 2:1 ellipse, at input 0° archived 1.9863, 45° .5103, 90° 1.9863, 135° .5000, while direct geometric long/short remains 1.9765–1.9863. Source audit `analysis/v5/audit_outline_rotation.py` retains this numerical check. This is not new evidence or an estimate of bias magnitude in the actual field photos. It is a previously documented limitation now explicitly linked to PR200's fixed source endpoint. Numerical robustness of the current outline–temperature-seasonality slope cannot establish climate-associated biological head-shape adaptation. A rotation-invariant measurement or a validated anatomical axis requires original masks/images; no remapping of archived scalar aspect values suffices. The existing angle reference and optical chroma limitations also remain. Keep all three traits in the results but use photographic measurement terminology and do not promote outline to a functional adaptation claim. No new photo audit executed.

Refit status at checkpoint: 12 angle shards in fit step, 24 queued (chroma/outline); no completed shard artifact yet. All running source-free tests and authentication passed. No new fit or duplicated execution launched.
