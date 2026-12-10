# PR245 result audit (2026-12-10)

Empirical run 48513953814 completed successfully. This audit is based on the exported aggregate artifacts, not a refit or an ancestry estimate. Original workflow artifact: 16387164168, SHA256 2d62813143d73e7cba393134593ea991f3ba90768899b677fab57bca747a42b7.

## Reproducibility

The independently executed audit script `audit_part2_source_conditioned_climate.py` (commit 3a7acd761eeefa4938069c5adcb3e914d84e1e81; exact local/GitHub blob 29ee04b6a16b31eba950390b2b1c81986d0b5542) verified all 114,816 regional rows, 2,496 summary rows, and 156 source-prior rows; 46 North American C. arvense regions and 13 prespecified source scenarios. The PR243 all-native baseline replay maximum absolute difference was 1.00614e-16 across 8,832 rows; PR234 target frequency replay was 2.30371e-15 across 552 rows. No recipient marks were used to fit donor fractions.

Run:
```sh
python analysis/v5/audit_part2_source_conditioned_climate.py pr245-source-conditioned-climate.zip pr243-native-transport-replay.zip founder-pr234-aggregate.zip --out pr245-aggregate-audit
```
The retrospective complementary-category audit computes all three middle categories from both tails without counting unsupported climate mass twice (14,352 rows; 936 full-frequency summary rows including the original tails). Leave-one-region-out checks recompute the mean residual interval, not the fitted transport model.

## Outcome: photographed-month climate, represented floor, full-frequency functional

Counts below require the regional mean residual interval to have the stated sign under BOTH observer and record weighting. These are scenario sensitivity counts, not independent tests or p-values. LOO requires the same sign after every single-region omission under both weights.

| Endpoint | Direction | Scenarios / 13 | LOO / 13 |
|---|---|---:|---:|
| Low chroma | negative | 11 | 10 |
| High chroma | positive | 3 | 3 |
| Low angle | negative | 13 | 13 |
| High angle | negative | 10 | 9 |
| Middle angle (complement) | positive | 12 | 12 |
| High outline | negative | 11 | 10 |
| Low outline | positive | 3 | 2 |
| Middle chroma | negative | 1 | 0 |
| Middle outline | either | 0 | 0 |

For low chroma, both western-only core and broad scenarios retain zero in the residual bounds. All eight mixed/eastern scenarios with east fraction >= 0.25 and all three all-native/Europe scenarios have negative bounds under both weights. This does not identify actual ancestry or justify assigning equal probabilities to scenarios. With annual climate, only 2/13 scenarios show a negative low-chroma interval under both weights, and low angle is negative in 7/13 (6/13 LOO); middle angle positive in 4/13 (3/13 LOO). Broad missing-mass bounds under annual climate matter.

For observer weighting (equal region average), observed low-angle frequency is 16.808%, middle-angle 65.062%, and low-chroma 17.169%. Under the European equal-region source scenario, photographed-month prediction intervals are 20.125–21.202%, 59.894–60.971%, and 19.926–21.004%, respectively. Under the western-core-only scenario they are 17.970–24.501%, 58.872–65.404%, and 15.664–22.196%. Thus the low-angle deficit remains in every tested source scenario, while low chroma and middle angle need not depart from western-core predictions. Intervals are deterministic bounds allowing arbitrary frequency in the missing climate mass, not sampling confidence or credible intervals. Middle angle is a derived complement and not independent evidence of selection.

## Interpretation and limits

A western-only source-composition scenario is compatible with the observed low-chroma mean under photographed-month transport, so low-chroma deficits alone do not reject source composition. The more robust low-angle deficit and common middle-angle surplus show trait-specific frequency differences that the prespecified geographic donor mixtures and climate-conditional reference cannot fully reproduce under the photographed-month specification. No conclusion of adaptation, stabilization selection, evolution after introduction, actual ancestry fraction or causal climate effect follows; unobserved source populations, observation bias, climate-model uncertainty and demographic history remain alternative explanations. Phenological dates refer to observation months, not independently measured flowering seasons. Only C. arvense has the historical geography constraint here. Do not extrapolate to C. vulgare.

No Part I or other Part II locked estimator, manuscript, or main change. Keep this branch as a completed sensitivity/identification analysis. A separate independent historical source identification or validated observation-stage correction is needed before stronger attribution; do not tune donor weights to explain the target frequencies.
