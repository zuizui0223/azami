# V18 — Part I result register and author-approved R2 freeze (2026-12-09 JST)

Author requests version V18. This version registers the adopted R2 V16.9 common242_original specification without a new fit. It does not re-open model selection or require a common spherical geography trend. R1 evidence remains the V16.6/V16.8 regional analysis; its among-taxon joint result is unresolved and its method is not frozen as a fully grid-free hierarchy. No Part II or main manuscript changes.

## R1: climate-associated resemblance and differentiation, current evidence
All 242 candidate taxa, 155209 common-head observations, 7747 allocated centers, 7718 joint-usable centers. Five climate axes; 32.09923159127022 km Gaussian regional weighted medians, historical occupied-cell anchor allocation, 24 draws and 499 original permutations. Actual contributors 114 within, 136 among (fixed labels). R1 has no section hierarchy and is not the observation-level R2 model. Positive excess means resemblance; negative means differentiation relative to comparison and permutation reference.

| Endpoint | Within excess / Holm P | Among excess / Holm P |
|---|---|---|
| Joint three traits | +.107318 / .004 | -.010427 / .292 |
| Angle | +.058722 / .016 | -.015403 / .086 |
| Chroma | +.054684 / .012 | +.026722 / .012 |
| Outline | +.053456 / .024 | -.020691 / .024 |

Reclassified groups retain the same substantive directions for all eight contrasts (joint within .126800 Holm .004, among -.008509 Holm .400; among chroma .029404 Holm .012 and outline -.034340 Holm .012). All within observed contrasts remain positive when source-record and taxon uncertainty are propagated (joint .106800 [.049902,.186535]); all among intervals span zero (joint -.010746 [-.070043,.066039]; chroma .026779 [-.025285,.073702]; outline -.021091 [-.073543,.059350]). These intervals are for observed all-minus-analogue contrasts, not permutation-centered excess. Permutation P values are conditional and not spatially calibrated; marginal among signals should not be described as robust differentiation/resemblance. No change to R1 estimand or new fit. See V166_ALL242_REGIONAL_RESULTS_20261209.md and V168_FIXED_REGION_PRECISION_REFITS_20261209.md.

## R2: locked V18 observation-level hierarchical model
Author-approved model lock V169_R2_AUTHOR_APPROVED_MODEL_LOCK_20261209.md controls. Five climate axes, 242 accepted taxa, endpoint-specific native records angle 170064, chroma 186436, outline 176047. Sampled taxon climate means and within-taxon centered climate variables; random taxon and known-section intercepts and within-taxon slopes; unmapped taxa retained, known-mapping indicator; independent within-taxon Matérn 3/2 residual covariance (Vecchia15), fixed archived covariance ratios/ranges; 152 taxon/section modeled blocks. No grid aggregation, extra shared spherical trend, or observer effect. No new covariance fit or full phylogeny. Pointwise block-score intervals and Holm45 family; delete-modeled-block conditional jackknife retained. Different estimand from historical screened signed pairs. No causal or true gravity posture claim; cross-taxon spatial confounding remains possible. Previously completed V16.9/V17.0 geography audit is retained transparently, not a routine required sensitivity.

All 45 estimates (beta / Holm45 P, block-score inference):
| Trait | Climate axis | Among | Within | Among minus within |
|---|---|---|---|---|
| angle | annual_rain | +0.120427 / 0.00014550957 | +0.014046 / 1 | +0.106382 / 0.0035930094 |
| angle | mean_temperature | -0.027445 / 1 | +0.033336 / 1 | -0.060782 / 0.18777885 |
| angle | radiation | +0.009386 / 1 | -0.034214 / 0.53738959 | +0.043600 / 1 |
| angle | temperature_seasonality | -0.003136 / 1 | -0.003649 / 1 | +0.000513 / 1 |
| angle | precipitation_seasonality | +0.048603 / 1 | -0.026253 / 1 | +0.074856 / 0.90341463 |
| chroma | annual_rain | -0.138257 / 0.020989182 | +0.043583 / 0.37398359 | -0.181840 / 0.0003432808 |
| chroma | mean_temperature | +0.138142 / 0.11588487 | -0.036140 / 0.36525075 | +0.174282 / 0.025181494 |
| chroma | radiation | -0.322962 / 6.2409684e-08 | -0.014685 / 1 | -0.308277 / 6.1310177e-07 |
| chroma | temperature_seasonality | -0.049043 / 1 | -0.110266 / 1 | +0.061223 / 1 |
| chroma | precipitation_seasonality | +0.105230 / 1 | +0.045718 / 1 | +0.059512 / 1 |
| outline | annual_rain | -0.022261 / 1 | +0.027237 / 0.58133903 | -0.049499 / 0.4634566 |
| outline | mean_temperature | +0.018557 / 1 | +0.008796 / 1 | +0.009760 / 1 |
| outline | radiation | +0.014753 / 1 | -0.020843 / 0.10014308 | +0.035595 / 1 |
| outline | temperature_seasonality | +0.012156 / 1 | +0.039975 / 0.0064087713 | -0.027819 / 1 |
| outline | precipitation_seasonality | -0.031182 / 1 | +0.017943 / 1 | -0.049125 / 0.86761953 |

8/45 block-score and 5/45 delete-modeled-block Holm-supported. The five supported in both are annual rain/angle among and among-minus-within, annual rain/chroma among-minus-within, radiation/chroma among and among-minus-within. Annual rain/chroma among Holm .0209892 vs jackknife .136454; mean temperature/chroma among-minus-within .0251815 vs .051860; temperature seasonality/outline within .00640877 vs .233404. None of BIO15/chroma terms supported after Holm45 in V18. Prior regional BIO15/chroma association remains supported under that distinct estimand. Do not conflate it with V18 or claim original signed-pair rainfall/angle result recovered.

## Reproducibility
Verified source ZIP SHA256 and CRC for V16.9 (708763acff9993b6e5f5e6d6ab91dd4e8204266bcc9ba95c6783298a50f6c2b6), V16.6 (12be8ba030692f8c826257e712f105d7cea6d35a3a984c98e866c8168cb3d2d6), V16.8 (483b4729edb987eec4896100ef067086f5f2bb04f938bef8fe789978f64c0dda). Recomputed both V18 Holm45 families to max error 3.81e-15. Local user aggregate bundle azami_v18_part1_results.zip, 24088 bytes, SHA256 09a01d804076e4494c0ad20dce0df7d9c3a815bd335e9211fca6bfacf95a3dca, 11 members, CRC passed; includes all 90 locked R2 rows, all 270 R2 reference rows including geography, all 16 R1 permutations for 242 candidates, all 32 R1 uncertainty rows, support/diagnostics/receipts. No raw data or identifiers. Bundle generated by filtering already computed verified outputs, not a rerun or a new validation dataset.