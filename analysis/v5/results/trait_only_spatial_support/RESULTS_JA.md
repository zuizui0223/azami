# Climate-free phenotype spatial-support pilot — results (2026-12-09 JST)

Run [48232511497](https://github.com/zuizui0223/azami/actions/runs/48232511497), job 148059595130, commit 6bdf70fe955813fe539bab9d23230c5a5f75d196. All steps passed, including exact historical receipt and source authentication, dense covariance identity, fixed-intercept REML, whole-coordinate split, all six fits, inventory, private input cleanup. Artifact 16249659927, 3109 bytes, API SHA256 b8c2aa4ca5ef58a4d6fd987c518a9426f2aded882470623e0344a8133e96471a (ZIP bytes not independently hashed in this review). All 6 parameter, 3 prediction and 3 coverage rows retained at log precision. Independent inventory, count, variance-ratio, raw scale, Matérn .1 correlation-distance and RMSE skill arithmetic checks: maximum scaled absolute discrepancy 1.3205075365422744e-9. No empirical model refit by this audit.

## Observed results

| Trait | Full nominal within-taxon spatial share | Full/training correlation=.1 distance km | Held locations | Equal-taxon MSE skill vs training location mean | Skill vs training GLS mean |
|---|---:|---:|---:|---:|---:|
| angle | .0200262 | 34.8724 / 36.8567 | 33469 | .00390886 | .00259701 |
| chroma | .0896217 | 48.6802 / 68.1192 | 36681 | .01933733 | .01804732 |
| outline | .0132820 | 4.9906 / 7.2463 | 34644 | .00175558 | .00039932 |

Angle spatial variance 36.2044 degrees squared versus nugget 1771.6485 degrees squared (spatial SD 6.02 degrees, nugget SD 42.09 degrees). Angle heldout RMSE 41.4644 to 41.3833 degrees, improvement in 106/207 taxa. Chroma location-weighted MSE skill .0424775, equal-taxon improvement 119/208; outline improvement 95/209. Dense taxa influence the likelihood; equal-taxon heldout summary is a different weighting target. All six fits converge from both starts; outline has objective gaps 35.46/12.45, so its reported optimum is less stable. All retained, no model selection on climate outcomes.

## Interpretation and next decision

Weak modeled spatial fractions, especially angle and outline, and small random-coordinate interpolation gains argue against treating raw individual-record predictions from this pooled spatial field as a validated replacement for regional summaries. This is NOT evidence that regional medians are uninformative: averaging independent noisy observations may improve a regional location parameter even when individual prediction barely improves. Nugget is not identified measurement error; it includes genuine local and developmental variation and other unmodeled processes. No uncertainty intervals for spatial parameters or prediction gains, no independent observer or geographic extrapolation assessment. Correlation distances are not cell diameters or optimum scales. No comparison of area averages or block-level reliability has yet been executed.

The useful next step is one climate-outcome-blind reliability audit on the two existing V14.3 supports (1°/5°). Split observers independently within taxon-cell when available, quantify coverage, split agreement and regional contrast relative to local spread, retain cells without enough support as unassessable rather than silently remove from original results. Do not select a scale by rain-angle coefficients or assume within-cell aggregation removes systematic photographic bias. If observer identities are unavailable, label a record split as weaker validation. Keep V14.3 original estimates, PR185, PR191 and Part II untouched. No new regional-scale or R1/R2 choice justified yet.
