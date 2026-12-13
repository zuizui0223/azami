# JTNM: common-dependence rank diagnostic (2026-12-13 JST)

## Scope
Following PR301's finite-depth and independent-pairing negative controls, compare fixed rank-based cross-block association signatures under a shared-dependence null. Source-free only; original S2 restoration remains blocked (HTTP403). No alternative data route, empirical regional fit, manuscript edit, or main merge.

## Design
11 scenarios x 3 equal per-arm depths (16,64,256) x 200 replicates = 6,600 datasets, two statistics per dataset. Strictly increasing marginal transformations in arm 1 change location, scale and shape without changing the population copula. Within-arm componentwise midranks, then compare cross-block covariance matrices of rank features. Linear subset uses standardized centered ranks. Primary enriched statistic additionally uses quadratic rank features and pairwise within-block products; statistic is squared Frobenius distance. 99 pooled pseudo-rank permutations with within-permutation reranking. This is an approximate reference, not an exact exchangeability theorem. The target is a finite-dimensional signature, not arbitrary full copula equality. Linear subset is a sensitivity; no post hoc selection or combined unadjusted test.

## Results
All 30 null cells (five scenarios, three depths, two methods) have individual Wilson 95% intervals containing 0.05; linear rejection range .025-.080, enriched .030-.075. Null scenarios: scalar independence, equal positive Gaussian dependence, equal t-copula dependence (df3), joint independence and equal positive joint dependence. In the extra stress scenario only within-block correlations change while E and T remain mutually independent; rejection ranges .025-.070 across both statistics. These are limited iid continuous simulations, not general calibration.

| Joint scenario | Per-arm n | Linear rejection | Enriched rejection |
|---|---:|---:|---:|
| Independence | 16 | .045 | .060 |
| Independence | 64 | .045 | .050 |
| Independence | 256 | .065 | .065 |
| Same positive | 16 | .080 | .050 |
| Same positive | 64 | .055 | .050 |
| Same positive | 256 | .045 | .075 |
| Reversal | 16 | .990 | .560 |
| Reversal | 64 | 1.000 | 1.000 |
| Reversal | 256 | 1.000 | 1.000 |
| Rewiring | 16 | .795 | .390 |
| Rewiring | 64 | 1.000 | 1.000 |
| Rewiring | 256 | 1.000 | 1.000 |
| Nonlinear | 16 | .060 | .200 |
| Nonlinear | 64 | .040 | .870 |
| Nonlinear | 256 | .065 | 1.000 |
| Within-block only | 16 | .050 | .025 |
| Within-block only | 64 | .070 | .065 |
| Within-block only | 256 | .045 | .025 |

Scalar nonlinear power enriched .235/.850/1.000 at n16/64/256 vs linear .065/.040/.050. The enriched statistic loses power against linear alternatives at small n. Nonsignificance is not equivalence. These rates measure specified synthetic changes only, not actual thistle effect sizes.

## Verification
All 13,200 result rows, 66 summary cells, no duplicate keys; independent regrouping reproduces rejection rates exactly. Six dimension/depth monotone invariance self-tests passed. A multi-scenario run timed out after three completed scenarios; remaining scenario ran separately with unchanged fixed seed/design. Initial CSV aggregation used default pandas NA parsing and omitted cells labelled null; corrected read with keep_default_na=False, asserted 66 cells, independently checked all rates. No full byte-for-byte simulation replay claimed. Source/results ZIP supplied in conversation, CRC verified 16 members, SHA256 99d06204bbdf572f2f829968f64c0a8731b6149ba8fe57d8f585a9c571fccb80. Local package includes source, all rows, summary and receipt.

## Next gate
Before any empirical inference: fixed blocked or hierarchical resampling compatible with region/observer clusters, unequal effective support and tie-heavy measurements; calibrate under spatial and observer-dependence nulls. Componentwise rank invariance does not resolve geographic structure, effort, detection, omitted variables, or changes in within-block structure in general. A fixed cross-block covariance signature does not identify causal dependence, fitness or full niche adaptation. Restore authorized original S2 access only when permitted. Preserve existing PR298, R1-R4, Part I and manuscript.
