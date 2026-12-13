# JTNM stage 4: spatial and observer cluster calibration (2026-12-13)

## Scope
Source-free only. Prior S2 access refusal (HTTP403) remains unresolved; no new attempt to restore protected data or change credentials. No S2 empirical inference, no Part I, R3/R4 lock, main or manuscript changes.

## Method
Compare the record-weighted cross-covariance of componentwise empirical midrank features in the two arms (population covariance denominator, not previous n-1 pilot). Three environment and three trait coordinates; linear signature 9 entries, enriched signature 81 entries (linear, quadratic, within-block products). Target is a finite marginal cross-block signature, not full copula equality or a causal local response.

The influence of adding z to the mid-distribution rank of x_j is 1(z_j<x_j)+0.5*1(z_j=x_j)-u_j. Covariance influence is the centered feature outer product minus its mean plus the two feature-derivative expectation terms accounting for rank estimation. Compute by sorted suffix sums with ties. Aggregate influences within independent units, use G/(G-1) correction for each arm's sandwich covariance, and compare squared Frobenius distance with 499 Gaussian multiplier quadratic-form draws. Arms are independent in the simulations. Cluster approximation, not exact permutation.

Compare record, geography, observer, and connected components of the geography-observer bipartite graph. Ten fixed scenarios × three independent-unit settings (8,24,64) × 200 replicates = 6000 datasets. Nested clusters contain 4 observers and 2 records per observer. Include differing cluster sizes/variance, ties, crossed observers, and a single giant connected component. Identical population copulas in five null scenarios despite increasing marginal transformations. Strong alternatives are illustrative and not focal species effect sizes. Minimum eight units is a computational gate, not a general adequacy threshold.

## Null calibration
| Statistic | Record | Geography | Observer | Connected component |
|---|---:|---:|---:|---:|
| Linear | 3.0–62.0% | 2.5–7.5% | 2.5–33.0% | 2.5–6.5% |
| Enriched | 3.0–87.0% | 0–5.0% | 0.5–43.0% | 0–2.5% |

Connected component linear: all 15 individual Wilson95 intervals contain 5%; enriched 11/15 upper endpoints below 5% (conservative). Nested same-copula at setting24 (192 records/arm): linear rejection record/observer/geography/component 60.5/33.0/5.0/5.0%; enriched 77.0/39.5/1.0/1.0%. Crossed same at 64 components: linear 57.0/21.0/7.5/4.0%, enriched 77.5/20.5/5.0/2.0%. Unequal setting24 (24 vs48 components): component linear5.0%, enriched0.5%.

## Power using connected components
| Scenario | 8 linear/enriched | 24 | 64 |
|---|---:|---:|---:|
| Reversal | 100/81.5% | 100/100% | 100/100% |
| Rewiring | 96.5/44% | 100/100% | 100/100% |
| Nonlinear | 4/0.5% | 3/96% | 5.5/100% |
| Geographic-only change | 10/0% | 74/16.5% | 99/86.5% |

Geographic-only change is NOT false positive for marginal signature: only between-location association changes, while within-location residual association remains independent. Correct uncertainty does not identify within-location response. Giant-component stress: one independent graph component and four observers, both methods correctly withhold tests; geography-only enriched rejection 11.5/65.0/97.0% at nominal 8/24/64 geography units. The graph needs actual empirical support and residual cross-component spatial dependence checks.

## Audit and next gate
All 48000 slots (45600 computed, 2400 unsupported) and 240 summary cells verified by independent regrouping, 16 finite-difference checks including ties and grouped contamination, monotone invariance and graph identities. One full scenario (crossed same, 600 datasets) replay byte-identical; full rerun not claimed. Local source SHA256 f25271e007725b8bf03019b419f8d8d66c451f4444fad83b0cdae14733ce0a82; summary SHA256 46f7c9ac1ce0cd2043ab9c28a8de62425c0f856cea730648fc50d124b9719f7d; draws SHA256 1fa40d4f6b366c79810bc6a2c3e162ccae2fd3a7147f15e3cfac275a8d32f72e. Companion local ZIP d8686ec79c5da28b52da6121b77c9cd703913d862cd333454863d1e634bde922, full code and CSVs, ZIP integrity pass. Reproduce with OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python jtnm_cluster_calibration_20261213.py OUTPUT_DIR all.

Before empirical application: construct actual shared observer/geography graph across BOTH arms, use a joint covariance if cross-arm observations share components, assess remaining spatial dependence and uneven influence. Separate within-location vs between-location rank signatures; validate nonlinear test calibration without post hoc choice. Conservative enriched test not a nominal-level validation and nonrejection is not equivalence. No actual cutoff adoption, empirical result or evidence of biological causality.
