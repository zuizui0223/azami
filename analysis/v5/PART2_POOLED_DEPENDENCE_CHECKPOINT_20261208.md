# Pooled trait dependence checkpoint — 2026-12-08

Input: certified Part II run 47973260481, artifact 16128169940. Actual downloaded ZIP SHA256 c75a9dee3e4346fb24ae502ae39807ea8a021f9440ed25b5e986e5e5a9833ca8 matched API digest; ZIP CRC passed. All 12 fit certificates passed, maximum objective gap 4.41692154e-5. Local aggregate calculation independently checked normalization, 27-bin index, signed probability deltas for all 78 comparison groups. Reproduction script: part2_pooled_dependence_checkpoint.py. No refitting or new analysis of source records.

Raw-core95, local opposite-class support, equal shared-stratum record weights:

| Species | Model | Joint TV | Independent-marginal TV | Pooled IPF association remainder TV |
|---|---|---:|---:|---:|
| CA | observed | .16825 | .07855 | .17530 |
| CV | observed | .17227 | .07092 | .17224 |
| CA | space-only | .01682 | .01334 | .00870 |
| CV | space-only | .01029 | .00846 | .00591 |
| CA | climate-space | .01888 | .01244 | .01365 |
| CV | climate-space | .01989 | .01708 | .00830 |

All three historical novelty definitions show observed joint TV greater than independent-marginal TV in both species at shared-stratum weights. Old-core95 CA has zero bins, so pooled IPF not attempted there. For raw-core95 CV the ordinal covariance change angle/chroma +.02268, angle/outline +.00939, chroma/outline +.02337; CA -.00247, +.01569, -.05081. These are pooled categorical covariances, not continuous-trait correlations or conditional within-location dependencies.

Native vs novel observed pooled joint TV CA .04849, CV .04559; independence TV .04365/.04987; IPF remainder .02258/.01668. Thus high broad-scale repertoire sharing is compatible with larger local class contrasts. Different cohorts and target weights; no direct effect-size comparison or independent replication.

Important limitations: these are point estimates from aggregate compositions. Changing the joint distribution relative to its independent product can reflect shifts in regional/within-class mixing, not changed conditional trait associations. TV distances are not additive; do not label difference or remainder as a percentage of causal redistribution. IPF preserves the reference log-linear interaction pattern and matches target margins, with exact signed-bin decomposition; its pooled remainder is not evidence of a within-location interaction. Crucially, certified field estimates reproduce only small local contrasts, not the magnitude in the observations. No new confidence intervals, tests, genetic interpretation, or causal climate claims. The new section-aware four/five-axis conditional analysis (runs 47975791698 and 47976151081) is separate and still pending at this checkpoint. Do not use this aggregate diagnostic as a substitute for its results.

## All-trait and weighting sensitivity audit (certified artifact, no refit)

Reopened the same artifact 16128169940 locally, verified ZIP SHA256 and CRC. Compared the full local R4 marginal frequency output: 54 model/definition/species/trait combinations under shared-stratum weights, all three bins per combination. The observed high-outline-ratio frequency increases in both species for all three historical novelty definitions when strata are balanced:

| Species | Novelty definition | Observed raw-record delta (pp) | Observed shared-stratum delta (pp) | Pointwise interval (pp), shared | Space-only shared (pp) | Climate-space shared (pp) |
|---|---|---:|---:|---|---:|---:|
| CA | raw_core95 | +1.311 | +0.765 | [-3.170,4.926] | -0.537 | +0.666 |
| CA | old_core95 | +1.924 | +2.445 | [-13.058,16.723] | -0.844 | +0.398 |
| CA | raw_density_surplus | -0.004 | +5.372 | [-7.514,22.333] | +0.209 | +0.140 |
| CV | raw_core95 | -2.065 | +5.355 | [-3.392,18.373] | -0.207 | -0.453 |
| CV | old_core95 | +0.761 | +7.620 | [-0.479,17.777] | -0.093 | -0.032 |
| CV | raw_density_surplus | +0.560 | +7.447 | [-0.670,19.235] | -0.059 | -0.248 |

No interval excludes zero; sensitivity to weighting and field non-reproduction are explicit. Do not claim general shape evolution. Photographic outline ratio is not calibrated 3D morphology.

CV pooled ordinal covariance changes in balanced observed comparisons across raw-core95 / old-core95 / density-surplus: angle–chroma +.02268 / +.02857 / +.02918, chroma–outline +.02337 / +.02947 / +.02533. The latter changes from -.01776 to +.00560, -.02541 to +.00405 and -.03103 to -.00570, respectively. Angle–outline is not direction-consistent. CA has no pairwise covariance change with identical sign under all three definitions. CV covariance directions are not preserved under raw-record weighting, and field models yield much smaller or reversed contrasts. No sampling intervals on these pooled covariance changes. This suggests a candidate geographically standardized change in observed trait association, not demonstrated within-site trait integration or climate-induced rewiring.

Additional observations: CV raw-core95 middle chroma gain +5.578 pp [0.503,12.620] and low chroma loss -5.185 pp [-9.649,-2.212] under shared strata. CV middle angle declines under all 3 definitions (-.879, -11.578, -6.878 pp); pointwise intervals exclude zero only old-core95 and density-surplus. CA angle responses change sign across boundaries. Retain all endpoints; no new multiplicity-adjusted inference, no post hoc selection as confirmatory.

Conclusion: high-outline enrichment and CV weakening of negative chroma–outline covariance are exploratory candidates, but do not upgrade to manuscript claims without checking the already-running four/five-axis hierarchical joint-dependence models. No new model or rerun launched.
