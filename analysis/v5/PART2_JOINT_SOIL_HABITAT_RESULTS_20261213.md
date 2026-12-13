# Part II — verified local habitat and soil × habitat composition results (2026-12-13 JST)

## Provenance and independent replay
PR306 run 49052062983 SUCCESS, artifact 16650193220, SHA256 036b7782dc091e490dcb1471d8b95f5a9b80e645ad719c5403ee917548b54989. PR307 run 49052447127 SUCCESS, artifact 16650352983, SHA256 087e036027d55616952b1a016bfb0137373239756fbdd8676e07f493d38e136a. Both original ZIP hashes and all 15 member CRCs verified locally. All 161089 original S2 records; all 768 and 512 conditions descriptive; 69790 + 181720 aggregate cells. Independent local vectorized grouping of original fine-cell masses reconstructed eligible support, native model predictions, both TV scores, signed residuals, factorial/Shapley identities, and conservative missing-support bounds: 1104423 numerical comparisons, max absolute error 1.6364687383e-13. No independent raw raster or individual-level refit. Original PR273 replay max 9.9312919e-17. Local verified_scores.csv has 5120 metric/weight rows.

## Primary descriptive comparison
All years, 3×3 habitat, common climate-availability adjustment, target weighting, biome parent for BIO4 and biome×BIO4 parent for traits. Four settings per species/outcome (two background definitions × two original observation weights). Positive gain = reduction of TV relative to native parent on identical supported cells. Values below percentage points of TV, not causal explained variance or confidence intervals.

| Species | Outcome | Forest marginal gain | Forest conditional gain | Joint marginal gain | Joint conditional gain |
|---|---|---:|---:|---:|---:|
| CA | BIO4 | -0.468 to +0.292 | -0.382 to -0.099 | -0.298 to +0.547 | -0.475 to +0.389 |
| CA | angle | -0.226 to -0.124 | -1.642 to -0.143 | -0.983 to -0.491 | -3.812 to -1.381 |
| CA | chroma | -0.456 to -0.306 | -1.749 to -0.116 | -0.195 to -0.046 | -3.740 to -1.268 |
| CA | outline | -0.848 to -0.297 | -2.300 to -0.911 | -1.250 to -0.372 | -4.129 to -2.012 |
| CV | BIO4 | -0.444 to +0.083 | -0.784 to +0.117 | -1.250 to +1.216 | -2.318 to -1.102 |
| CV | angle | -1.487 to -0.835 | -2.488 to -1.133 | -1.060 to -0.655 | -4.371 to -2.109 |
| CV | chroma | +0.143 to +1.259 | -1.489 to -0.827 | +0.423 to +0.669 | -2.055 to -0.605 |
| CV | outline | +0.307 to +0.573 | -3.016 to -1.437 | -2.020 to -0.589 | -4.782 to -2.531 |

Forest conditional improves 2/32; joint conditional improves 2/32, all 24 trait comparisons worsen in each test. Forest marginal improves 12/32; joint marginal 8/32. CV chroma pooled supported target TV reduction forest 1.8–17.8%, joint 5.6–9.8%; CV outline forest 25.5–52.5% but baseline TV only 1.09–1.28pp and conditional TV worsens; joint reverses this result. All primary full-target conservative gain intervals include zero. Forest target retained mass for traits CA93.2–94.2%, CV89.3–89.5%; joint CA84.8–87.2%, CV79.8–81.4%. Do not compare gains across differing support as additive. Across all-year common-availability scales and biome parents, conditional improvement forest 8/96, joint 4/64, all joint CV 0/32. No conservative full-target gain sign resolved in these sensitivity sets.

## Habitat composition (raw observer-weighted, buffer200km, all years, 3×3)
Closed+open forest observation mass CA20.38→37.54%, CV23.73→45.61%. Forest-side + open-side edge CA27.85→24.31%, CV28.08→21.39%. Crop CA12.58→4.25%, CV10.94→2.53%; built CA29.55→21.83%, CV27.80→19.70%. Static 2019 satellite classification, not measured occupied microsite or selection relative to area. Forest class does not establish true forest interior. All habitat point/neighborhood labels present in original S2, while comparative support is incomplete.

## Interpretation
Broad habitat composition differs substantially between observed native and introduced ranges, but categorical habitat and soil do not consistently reconstruct within-context head phenotype redistribution. Small pooled CV chroma improvement coexists with conditional deterioration: an aggregated distribution match is not evidence of local conditional transfer. Cannot conclude that habitat has no biological effect, that climate/soil are independent causal factors, or that remaining differences reflect selection/genetics. More fine conditioning reduces sample support and can increase noisy native probabilities. No full-PC3 availability, height, historical vegetation, pollinator, or field competition analysis in this test. Next distinct diagnostic, if needed, is held-out-native calibration of categorical cell estimation or continuous partial pooling with geographically independent native validation, on identical recipient support; no posthoc threshold search. Part I/main/manuscript unchanged.
