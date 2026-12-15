# Part II: all-trait marginal diagnostic results

## Outcome

The fixed predictor was evaluated jointly and for all three trait marginals using the same sampled trait vectors. C. vulgare chroma has a small positive marginal point estimate in both ranges. All three C. arvense marginals and the C. vulgare orientation/outline marginals have negative aggregate point estimates. **This descriptive diagnostic does not change the original hypothesis-test result.**

| Species | Score | Native skill (%) | Introduced skill (%) | Difference (points) |
|---|---|---:|---:|---:|
| Cirsium arvense | joint | -0.589 | -0.834 | -0.245 |
| Cirsium arvense | chroma | -0.511 | -0.737 | -0.226 |
| Cirsium arvense | angle | -0.510 | -0.881 | -0.372 |
| Cirsium arvense | outline | -0.714 | -0.671 | +0.043 |
| Cirsium vulgare | joint | -0.296 | -0.424 | -0.128 |
| Cirsium vulgare | chroma | +0.383 | +0.262 | -0.122 |
| Cirsium vulgare | angle | -0.484 | -0.636 | -0.152 |
| Cirsium vulgare | outline | -0.781 | -0.935 | -0.154 |

Skill is `1 - conditional loss / unconditional loss`. Negative values mean greater predictive loss, not a reversed trait cline. Each marginal is assessed with its one-dimensional absolute-distance energy score; the joint score uses three-dimensional Euclidean distance. Marginal scores are not additive components of the joint score, so the result does not establish that other traits cancelled a chroma effect.

## Numerical and biological uncertainty

For C. vulgare chroma, the independent Monte Carlo stream also gives positive aggregate point estimates: native +0.570%, introduced +0.241%. However, the primary stream's 6-MCSE-plus-rounding guards include zero: native [-0.575, +1.341]%, introduced [-0.445, +0.968]%, and introduced-minus-native [-1.311, +1.067] percentage points. Each range has two positive and one negative held-out fold point estimate.

All 24 independent-stream comparisons are within their numerical tolerance, but this does not guarantee the signs of small contrasts. For example, the C. arvense orientation contrast changes from -0.372 points in the primary stream to +0.055 points in the independent stream. These guards address numerical integration only. No new biological bootstrap interval, p-value or hypothesis-support rule was computed.

## Existing fold and neighborhood diagnostics

The joint failure is not confined to one held-out group. C. arvense native/introduced and C. vulgare introduced have negative joint point estimates in all three folds; C. vulgare native has one small positive fold and two negative folds. Each fold contains multiple geographic blocks and is not one independent region.

The 512-neighbor predictions are geographically concentrated. Evaluation-weighted neighborhood block ESS is 4.24 / 3.01 in native / introduced C. arvense, and 4.17 / 3.18 in C. vulgare. The evaluation mass with neighborhood block ESS below 4 is 51.9% / 77.1% and 49.8% / 73.0%, respectively. These are descriptive concentration measures, not new exclusion criteria, counts of truly independent populations, or proof of the cause of poor prediction.

## Fixed conditions and validation

All 161,089 joint-valid records are retained with positive climate weights, without observer inputs or new thinning. The original five CHELSA sources, species counts, 327 physical blocks, three folds, k=512 inclusive neighborhoods and random streams were retained.

Climate weights were reconstructed from the saved 45-feature logistic parameters and spline knots, with no new fit. Training scales were restored from the original final receipt; recalculation served only as an identity check. The original three-trait projection ordering and sampled vector indices were preserved for all four scores.

The six joint reference comparisons replay to machine precision: four are bitwise identical and the other two differ by 2.22e-16 in skill. All six are within the frozen 1e-10 implementation tolerance. The previous optimizer-run differences are not overwritten; this diagnostic reuses the final saved parameters.

Independent aggregate audit: **11/11 checks passed**. It reconstructed 192 fold losses and all eight summaries, paired numerical errors and 24 independent-stream comparisons from 49,152 aggregate draw rows. It does not reopen protected individual records, prove biological interval coverage, or infer plasticity, genetic sorting or temporal recovery.

## Provenance

- [Diagnostic plan](PART2_PREDICTION_DIAGNOSTIC_DESIGN_20261215.md), fixed before this diagnostic's outputs were inspected, after the original test result was known.
- Analysis commit: `2d63772f942a7e989c4e95eb645369d3dc9905bb`.
- [Run 49424053785](https://github.com/zuizui0223/azami/actions/runs/49424053785), completed 2026-12-15 00:00:36 UTC.
- Artifact: `16826050968`, `part2-prediction-marginal-diagnostic-aggregate`, 645,051 bytes.
- Artifact SHA-256: `6a74386ab89357b72da2f2fe2e48e17f3e0fed39621443ff4b030dfa6bdccdb1`.
- Diagnostic runner SHA-256: `970ae66a0911093a07cb975ff466dbdb2aa2ebdbbf3a8f08dd6b6354ac30fb85`.
- Diagnostic core SHA-256: `ebfcfc9f8d6ee26f45fa7e81562436f4f415298f1324fb4e0d9f2099313e22a3`.
- Independent auditor SHA-256: `b546215857eba779538743eca549cc7f289b5e9758a459bc9d19fe0af81e5cd0`.
- [Original hypothesis-test result](PART2_CLIMATIC_PREDICTION_TEST_RESULTS_20261215.md): both species remain `native_gain_not_established`.

Only aggregate outputs are distributed. Protected coordinates, individual trait records, observers and decrypted source archives are not included.
