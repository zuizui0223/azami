# Part II: unified distributional analysis (2026-12-03)

**Status: targeted post-feedback extension; V14.3 frozen estimates retained.**
The previous direct marginal analysis emphasized chroma; the supervisor's follow-up used mean, standard deviation, combined native outer quintiles and CDF gap for angle. The goal here is not to search for another positive endpoint but to make the analysis of all measured traits symmetric.

## Estimands and fixed cohort

Retain the two focal species, source-verified observation and climate records, observer-by-cell deduplication, complete three-trait QC, five annual climate axes, 1° equal-weight cells and two existing pair sets. Do not match on trait values.

1. **Range contrast:** native versus introduced cells matched on five climatic dimensions (C. arvense 457, C. vulgare 338 pairs), no native-support truncation.
2. **Novelty contrast:** geographic matching within the introduced range, analogous versus novel (outside native 95% corrected climate core; 30 and 146 pairs, respectively). Mixed/unclassified cells excluded from novelty groups, retained in full-range summaries. No native-support truncation, including rare values outside native observed extrema.

Full distributions (native, all introduced, analogous and novel) are descriptive. Matched distributions constitute separate inferential targets. The two contrasts are not interchangeable or experimental effects.

Primary representation: empirical observation distribution, each cell total weight one. Sensitivity: median of the same eligible observations in each cell, one vote per cell. This makes the latter comparable in scale to the Gaussian hypervolume while retaining identical records across traits. Raw archived cell medians used in prior hypervolumes are checked separately, not presumed identical.

## Fixed endpoints

For chroma, image-relative angle, projected outline, and both species, use identical endpoints:
- mean (location);
- SD and central 80% width (q90 minus q10);
- mass below the native q20, mass at or above native q80 (two separate tails);
- maximum absolute empirical CDF gap (distribution-wide statistic, evaluated at the pooled observed knots).

Native quantiles and scaling are fixed separately for species/trait/representation, from the entire eligible native reference. Tail comparisons are in percentage points, not counts. Both tails are retained, with no direction chosen from the results. Unit-dependent effects also expressed in native SD units. The three-trait hypervolume remains a separate multivariate set estimate; CDF distance measures a probability difference, not volume or selection.

## Inference

Range contrast: joint geographical endpoint bootstrap (3,999 draws, seed 20261203, preserves shared blocks), centered-bootstrap null approximation for scalar and CDF statistics. Not exact randomized exchangeability across ranges. Novelty contrast: enumerate whole-20°-region paired label reversals, and paired geographic-block bootstrap with 3,999 draws. Identical weights across traits/endpoints within each comparison. Pointwise percentile intervals; nonnegative CDF-gap intervals are descriptive, not a test against zero.

There are 72 primary tests (2 species × 3 traits × 2 contrasts × 6 endpoints) and 72 sensitivity tests. Report all, Holm-72 within representation and conservative Holm-144 across representations. Holm-36 within a fixed design/representation is provided as a supplementary scoped family, not an alternative chosen to obtain significance. Previously observed candidates make this an exploratory follow-up, not independent confirmation.

## Reconciliation with frozen V14.3

Reproduce the four original chroma endpoints' point estimates and the two low-chroma permutation probabilities as a separate gate. The old low-chroma test used joint native support; its estimand differs from the new full-distribution comparison. Preserve both; do not silently replace the earlier sample, inference rule or claim. No new biological conclusion before execution and output verification.

Code: [unified distribution tests](../../analysis/v5/v143_part2_unified_distribution.py). [Execution run 46998264436](https://github.com/zuizui0223/azami/actions/runs/46998264436). Only aggregate tables/curves and a receipt are uploaded. No new permission to release restricted original or processed row data.

## Unified distribution follow-up — completed

The symmetric two-species, three-trait, two-contrast analysis succeeded in [run 46998432010](https://github.com/zuizui0223/azami/actions/runs/46998432010), after correcting only numerical tolerance in the initial synthetic check. All 144 tests were estimated; none passed Holm correction in either 72-test representation or the joint family. The previous four targeted chroma point estimates and two raw permutation probabilities were reproduced. For interpretation of the new Part II results, use the [verified unified distribution report](PART2_UNIFIED_DISTRIBUTION_RESULTS_20261203.md). Keep the original focused-test history and full output; do not treat the broad null result as equivalence or revert to a narrower correction family to claim a new discovery. Current main manuscript is unchanged.
