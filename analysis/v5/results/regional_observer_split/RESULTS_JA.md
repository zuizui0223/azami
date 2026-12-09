# Regional observer-disjoint split audit — executed results (2026-12-09)

Run [48235113261](https://github.com/zuizui0223/azami/actions/runs/48235113261), job 148068157121, commit ac2cabec14962ddb40771a44ba297cb41a17b06a. All steps succeeded. Prior run 48234594604 failed because user_id was absent from the prepared S1 archive; fixed by joining independently authenticated original metadata by original obs_id. Exact 313350-ID match and historical observer coverage passed. All 157822 eligible records have known observer IDs. Original cohort and two grain count gates passed; no response-based exclusion. Aggregate artifact 16251093169, 50070 bytes, API SHA256 5775ade6d7c3424a23f780462f3b32a2208c6bade1ccbbc34a8c070997d0125b; ZIP bytes not independently hashed in this review. Workflow checked all 576 split-level rows. This directory retains the six support and eighteen summary rows at log precision; the full 576 replicate rows are in the artifact, not independently re-read here. Independent summary inventory, fraction and ordering checks passed (max fraction discrepancy 4.905653661069209e-11). These are not an empirical refit or a reanalysis of raw splits.

## Results

All 32 observer partitions produce estimable within-taxon concordance for every grain, roster and trait. The two historical grains differ in taxonomic composition. Common31 is the fixed set of 31 originally eligible coarse taxa, giving a roster-matched diagnostic (not identical occupied-area support).

| Scope / grain | Jointly assessed fraction, median | Angle half-median RMSE | Angle within-taxon centered concordance | Chroma concordance | Outline concordance |
|---|---:|---:|---:|---:|---:|
| All242 / 1 degree | .597005 | 39.3578 | .0264144 | .142240 | .0745171 |
| All242 / 5 degree | .738994 | 33.4406 | .0163780 | .222250 | .0333572 |
| Historical63 / 1 degree | .618449 | 37.5577 | .0479989 | .130906 | .0633511 |
| Historical31 / 5 degree | .808354 | 27.8914 | .0897921 | .275805 | -.00956817 |
| Common31 / 1 degree | .617191 | 38.2698 | .0658014 | .164067 | .0387130 |
| Common31 / 5 degree | .808354 | 27.8914 | .0897921 | .275805 | -.00956817 |

On common31, angle RMSE decreases 27.1%, chroma 31.8%, outline 34.3%; centered concordance changes +.0240, +.1117, -.0483, respectively. Descriptive point comparisons, not paired tests of scale. Angle concordance 10th–90th split quantiles .0140–.1068 (1°), .0388–.1474 (5°); chroma .1315–.1846 and .1887–.3170. They are partition spread, not confidence intervals. All242 fine/coarse have median 171/179 taxa represented, but only 122/99 with at least two jointly sampled cells. All242 within-taxon centered angle concordance remains near zero at either grain. Historical finer cells with >=2 known observers 5179/7117; coarse 709/814. Median assessable cells 4401.5/658 over the split banks. Same observer assignment is globally shared across grains/taxa, not independently sampled within cells.

## Decision and limits

Coarser aggregation improves agreement of the two observed regional medians in the assessed subset, but weak reproducibility of relative within-taxon regional angle differences remains. Chroma has more reproducible regional contrast; outline does not uniformly improve. Do not use the point values to declare a universal optimal grain, to claim all noise is measurement error, or to choose a climate model by significance. Poor concordance can reflect different individuals, actual phenological states, sampling of different sublocations and camera geometry; it is not direct evidence that the biological spatial field is absent. Independent angle references remain unavailable. Repeated partitions are not independent replications or calibrated sampling intervals. Conditioned on cells with both observer groups; singleton/rare regions remain visible and are not silently removed. Same source as earlier analyses. No new climate fit, exclusion or adjustment to historical results. The regional-scale rationalization question remains open; evaluate matched Wendland result before deciding whether any kernel-based representation is justified.
