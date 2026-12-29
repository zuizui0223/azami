# Original complete-case R2 replay — 2026-12-29

**Primary analysis:** original all-three-trait eligibility, identical original native observation roster (313,350), original measurement eligibility and value for orientation. Chroma and outline and their measurement validity are the only replacements. Historical loader, 1° and 5° medians, 40 observation / 8 cell gate, equal-taxon weighting, fixed projection and seed, all climate predictors, regional covariance and section mapping inherited without edits from d485c24ce0ed63835d46ffd0b7ea735dfc88a6d0. All 120 coefficients and 24 convergence diagnostics retained; no result-based selection. Three-trait common support is a diagnostic, not the primary dataset. The preceding trait-wise availability and angle-support explorations are **not** the adopted analysis.

Run: https://github.com/zuizui0223/azami/actions/runs/52428868916 (success). Aggregate artifact 18105712254, SHA256 32dd688f155cc9442a0dcd27a74f6f54a46eda3d7551116387094f687d4208a9, ZIP integrity verified. Historical point estimates at both grains reproduced. 24/24 models converged; some covariance fits have boundary parameters (see diagnostics). Original code and main branch not modified. New Actions launcher orchestrates old functions on verified derived input.

## Support
Pre-regional gate: old 157,822; final 158,607; intersection 149,022; 8,800 old-only and 9,585 new-only. Same raw native pool, no additional source records. At 1°, old 63 taxa / 7,117 cells / 153,843 observations; new 63 / 7,139 / 154,462; intersection 62 / 7,028 / 145,233. At 5° old 31 / 814 / 132,998; new 31 / 817 / 133,262. Orientation values and eligibility flags unchanged, max absolute difference zero on common support, and estimates and intervals for angle identical on common support at BOTH grains.

## Main effects (all eligible data; standardized beta, pointwise model-based p; Holm over 15 at each grain)
| Grain | Trait × climate | Old beta | New beta | Old p | New p | Old Holm | New Holm |
|---|---|---:|---:|---:|---:|---:|---:|
| 1° | Angle × annual precipitation | .1171 | .0456 | .0412 | .4356 | .5355 | 1.0000 |
| 5° | Angle × annual precipitation | .1829 | .1304 | .0491 | .1531 | .6879 | 1.0000 |
| 1° | Chroma × precipitation seasonality | .2059 | .1183 | .0005 | .0473 | .0076 | .7094 |
| 5° | Chroma × precipitation seasonality | .2263 | .2726 | .0065 | .00059 | .0976 | .00886 |

Within identical common observations, the angle × rainfall slopes remain exactly .11318 (1°) and .16090 (5°). Chroma × precipitation seasonality remains positive and Holm-significant on paired support at both grains: .2072 → .1892 (1°), .2524 → .2904 (5°). In full eligible observations, the relationship shifts by grain; not a universal loss of support. Outline standard deviation on common 1° cells increases .0963 → .1713 (equal-taxonomic weights); the radiation coefficient SE .08458 → .30712, mostly due to fitted residual-spatial variance .00678 → .09432. These are numerical diagnostics, not proof of biological causes or of measurement accuracy. None of the final outline associations reach pointwise p < .05. Angle weakened due to changed jointly complete observation support, not any modification of angle or statistical workflow. Original annual rainfall angle was nominally significant, not Holm15 significant in the inherited covariance analysis.

Full coefficient grid, support, convergence and coverage saved alongside this report. The primary results are final_full, not final_common. No change to paper or main branch pending review.
