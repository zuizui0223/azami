# PR225 — verified continuous marked SDM / joint HDR results (2026-12-10 JST)
Design 95dc4e43; execution 40770d8bef1a0f37ac7b01df428c74c77c200093; run 48459850648, both jobs SUCCESS. Downloaded actual artifacts, ZIP CRC all 10 members pass, SHA256 matches API:
- CA 16360563504: 376a40ff2828dc9b995039231d9ac685584b9f5c4c4c8c5590a0e570b7c1bd1f
- CV 16361665050: 14bfea38bbe79762616ca9d241c60816bb9c493faf55d19e6445342345c1ebaa
48 score, 360 HDR, 24 support, 108 fit diagnostic rows. Verified unique HDR keys, original source counts, support count totals, score gain identities, intersection/union Jaccard identities, probability bounds; no protected records downloaded. This is aggregate verification, not a second fit.

## SDM and conditional mark prediction
Positive gain favors climate versus area-only or environment-independent marks, as appropriate. Block-normalized relative intensity and equal-block scoring, globally observer-disjoint heldout folds; 399 conditional block bootstrap, fitted models fixed. Not calibrated species occurrence probability or global range prediction.

| Species/domain | All-record SDM gain [95% interval] | Complete-mark SDM gain | Conditional marks log-density gain [95% interval] | Conditional marks MSE gain |
|---|---|---|---|---|
| CA native | .333525 [.109708,.583034] | .296219 [.064331,.530453] | -.067015 [-.195862,.007850] | -.044253 [-.128283,.004919] |
| CA introduced | .455922 [.241215,.674722] | .495114 [.227808,.756295] | -.011982 [-.026328,.001484] | -.009775 [-.019198,-.001031] |
| CV native | .412689 [.249712,.571661] | .470957 [.296492,.654849] | -.020614 [-.040802,-.004859] | -.015232 [-.028810,-.004158] |
| CV introduced | .335340 [.043892,.596871] | .358089 [.059090,.619750] | -.053848 [-.081787,-.027604] | -.036504 [-.054926,-.019032] |

Supported all/marked observations: CA native 78549/45806 (17 blocks), introduced 70877/40520 (11 blocks); CV native 62333/30548 (11 blocks), introduced 85253/43822 (19 blocks). Original totals 297622 all, 161089 marked. Climate predicts within-heldout-block relative record intensity in both domains and species. This does NOT demonstrate mark-dependent establishment, between-block/global transfer, or independent biological validation. Native conditional Gaussian mark model fails to improve proper log score in any comparison; both CV intervals negative. Marked and all-record SDM fits have different training cohorts and are not paired model comparisons; do not claim that adding traits improves marginal SDM. Conditional mark coverage 92.7–95.1%; Gaussian model simulated 4.6–9.8% out-of-domain marks across replicate forecasts. NN extrapolation fraction CA native .568119/int .661090, CV .416939/.866684; single-axis range violations CA .000135/.002032, CV .017719/.165589. NN cutoff relative to native background mesh spacing is a diagnostic, not independent calibrated climatic novelty.

## Geometry (descriptive equal mean over six split-halves x two MC replicates)
| Species/domain/comparison | Climate density overlap | Trait density overlap | Joint density overlap | Joint Jaccard |
|---|---|---|---|---|
| CA introduced native reference vs observed | .436253 | .801584 | .344059 | .254929 |
| CV introduced native reference vs observed | .317043 | .858652 | .258236 | .232406 |
| CA introduced full forecast vs observed | .815836 | .748341 | .595594 | .416313 |
| CV introduced full forecast vs observed | .758182 | .792978 | .547634 | .405066 |
| CA introduced target-climate standardized forecast vs observed | 1 | .758380 | .643183 | .461744 |
| CV introduced target-climate standardized forecast vs observed | 1 | .803660 | .632150 | .489866 |
| CA native target-climate standardized forecast vs observed | 1 | .763067 | .644426 | .474212 |
| CV native target-climate standardized forecast vs observed | 1 | .799305 | .683142 | .518683 |

All 360 meet fixed pilot MC stability gates (minimum volume/union ESS CA 993.39, CV 939.85; minimum intersection ESS 1191.83/898.19; max relative Jaccard MC difference .127413/.148116; max quadrature objective gap 4.32e-12/1.04e-11). MC stability is not ecological uncertainty. Climate overlap 1 for standardized forecasts is by construction; independent HDR cutoff MC explains Jaccard <1 for identical climate center libraries. Full/conditional comparison is a descriptive prediction diagnostic. Joint overlap lower than projections is mathematically expected even without association change: neither a test of rewiring nor evidence of extra separation. CA native and introduced conditional joint overlap nearly equal; CV lower introduced descriptively, not tested against a paired null. Differences between native and introduced descriptive reference overlap retain geography, environmental composition, and observer biases. Positive SDM prediction and negative conditional mark prediction are distinct; do not rescue prior negative native transfer by changing outcome. Preserve earlier R3/R4 analyses.

## Next decision
One fixed nonparametric sensitivity using a continuous empirical native mark distribution and joint KDE conditional reweighting, compared against the exact same unconditioned KDE on matched heldout targets, with environmental common-support and proper predictive density scores. Same target climate for both forecasts, so only then assess joint HDR change relative to independence; no claim from comparing overlaps across dimensions. If no heldout gain, do not continue climate-only model search or promote the proposed coupling. Potential next independent questions: observed-month climate, true biotic/environment data or sampling bias, and within-destination rather than global transfer, each requiring its own evidence.
