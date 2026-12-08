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
