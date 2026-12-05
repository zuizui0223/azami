# Binary climate-analogue association with continuous geographic adjustment — fixed design, 2026-12-05

Author requested the hybrid model suggested after the continuous-distance intervals had narrowly included zero. This is a scientifically motivated, **post-result exploratory sensitivity** to the original analogue hypothesis, not an attempt to replace a failed test, achieve significance by tuning, or claim independent confirmation. All earlier estimates, null findings, and multiplicity families remain visible.

## Fixed comparison

Use the identical source, 1°/5° taxon rosters, native scaling, 24 eight-cell draws (seed 20261109), and pair population as the completed continuous-distance diagnostic (run 47474431569): all 28 unordered within-taxon pairs and all 64 cross-taxon cell combinations for every pair of taxa with different original dominant longitude sectors. There is no geographic cutoff or matching/caliper, and no climate-analogue eligibility restriction. Taxon-pair and draw intercepts are removed by within-group-draw centering. The continuous regression and original threshold-based observed statistic are replay gates; their historical values do not change.

Define A = 1 for non-analogue pairs (five-axis standardized Euclidean climate distance > original 0.9*sqrt(5/3) = 1.161895003862225), A = 0 for analogue pairs. No threshold tuning. Y = standardized three-trait Euclidean distance. G = great-circle distance in km; L = log(1+G/100). Use the previously fixed geography specification without alteration.

Unadjusted: Y = group-draw intercept + beta0*A.
Adjusted: Y = group-draw intercept + beta*A + gamma1*L + gamma2*L^2.

Positive beta means non-analogue pairs are more phenotypically distant after adjusting for scalar geographic distance. This is a conditional contrast, not a causal effect or a linear climate-distance gradient. Equal weight per taxon/taxon-pair, within-group-draw pair averaging, all 24 draws. Groups/draws lacking one climate category contribute to geography nuisance estimation but have zero centered variation in A. Report support: number of groups with at least one draw containing both categories, proportion of group-draws containing both, overall mean analogue fraction, residual climate-indicator variance, VIF, condition index, partial R2. Require >=10 informative groups and >=10 distinct informative taxa, full rank and >=95% valid bootstrap draws.

Same 3999 whole-taxon bootstrap draws (seed 20261205), with cross-taxon endpoint multiplicity products, as the continuous diagnostic. One family of four adjusted binary coefficients (2 grains x 2 scopes); report two-sided pointwise 95% and Bonferroni 98.75% individual percentile intervals, positive support only if adjusted lower bound >0. No new P-value or one-sided test, no alternative thresholds, no restriction to a favorable scale or species. Correction across these four endpoints is not a global error-rate guarantee across the historical suite of exploratory models.

The model controls the specified geographic distance function, not genetic distance, phylogeny, all spatial autocorrelation, geographic direction, barriers or causal confounding. Taxon resampling is conditional on the source cells, not independent resampling of all geographical populations. Binary and continuous coefficients have different units and are not directly comparable in magnitude. Different significance decisions do not demonstrate nonlinearity or a significant difference between models.

## Verification and stopping rule

Replay all four continuous estimates and diagnostics against pinned aggregate artifact 15912999207 (SHA256 e56774e146dc93654e9720999a98104eab5a7983440da1b6cda37ae04c88f51f), source 1a22974e75a01a9272f2c22aad5517ceb52dd642. Verify original within-taxon observed threshold statistic. Synthetic binary coefficient recovery and rank checks before source restoration. Export only four aggregate result rows and receipt; no observation, coordinates, individual taxon keys or group-level scores. Use existing protected runner and existing permissions, no release or repository visibility changes. No manuscript or poster changes until numerical verification. This is the final targeted geography specification in the current analysis; no further model/threshold or correction-family search after results. Report all outcomes alongside the original, distance-matched and continuous diagnostics.

## Execution

[Run 47476450809](https://github.com/zuizui0223/azami/actions/runs/47476450809), source 909090dc5ac845b60ec446b77e99827b16f75a76. Synthetic checks and encrypted source restoration completed, binary model and continuous replay step entered. No result inferred from job launch. Previous poster V14.15, manuscript, main, data permissions and inference decisions unchanged.
