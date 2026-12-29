# R2 stable 1° rarefaction convergence trial — 2026-12-29

Completed GitHub Actions run https://github.com/zuizui0223/azami/actions/runs/52432381614. Artifact 18108490318, SHA256 6d24ad46cfcc3b3d034986834c2c1395f2ac219fa3c49fa70b9d5e101d2ca3d8, archive digest and ZIP integrity verified. All six response covariance models converged. Original projection and conditional covariance SEs reproduced; batched climate eligibility tested against original implementation. No main/manuscript change.

## Predefined design
Original full and latest full three-trait complete-case cohorts (same 1° workflow and data eligibility as prior analyses), all five climatic axes × three traits. Only rarefaction randomness varies. Independent stable cell-keyed streams by SHA256 of taxon, cell, and schedule seed; draw the eight lowest independent uniform priorities for sampling without replacement. Three prespecified schedules 20261109, 20261110, 20261111, nested 24/100/500/1000 draws per schedule. Removal of first taxon verified to leave remaining draw lists exactly unchanged. Pooled estimates sum raw projection accumulators across three schedules before projection normalisation (72/300/1500/3000 attempted draws). Climate matching gate, within-pair projection, response/climate standardisation, quality/eligibility and covariance model unchanged. Model-based conditional intervals do not include schedule variation, which is reported separately. No selection based on significance.

## Main 1° results: pooled schedules
| Per-schedule draws | Old angle × rain beta | New angle × rain beta | Old chroma × precipitation seasonality beta | New chroma × precipitation seasonality beta |
|---:|---:|---:|---:|---:|
| 24 | .09533 | .07685 | .21029 | .16690 |
| 100 | .09266 | .07649 | .20171 | .16283 |
| 500 | .09649 | .07640 | .18828 | .14709 |
| 1000 | .09620 | .07564 | .18700 | .14744 |

| Effect (3000 pooled draws) | Original beta (95% conditional interval) | Original nominal p / Holm15 | Latest beta (95% conditional interval) | Latest nominal p / Holm15 |
|---|---|---|---|---|
| Angle × annual rain | .09620 [-.01254,.20493] | .08293 / 1.000 | .07564 [-.03412,.18540] | .17681 / 1.000 |
| Angle × radiation | -.14558 [-.29276,.00160] | .05254 / .73551 | -.05605 [-.20271,.09062] | .45385 / 1.000 |
| Chroma × precipitation seasonality | .18700 [.07647,.29752] | .00091 / .01369 | .14744 [.03731,.25757] | .00869 / .13036 |

All 30 pooled final coefficients saved, along with all independent schedules, intermediate checkpoints, convergence and support. None of latest 15 effects pass Holm15 at 3000 draws. Chroma × precipitation seasonality remains nominally positive (old and latest); old also passes Holm15. Angle × annual rain remains positive in all 1000-draw schedules but not nominally significant in either cohort. Original historical 24-draw estimate .11706 p=.04119 was sensitive to draw choice; latest original-mode .04564 p=.43560. Stable pooled old–latest gap .02056 rather than .07142 under historical sequential sampling. Pointwise intervals are conditional on the observed sample/model; absence of significance is not evidence of absence.

## Schedule stability
For angle × annual rain, between-schedule ranges shrink from .10095 to .00362 (old) and .10432 to .00206 (latest), comparing 24 vs 1000 per schedule. Original 1000-schedule estimates .09490–.09853; latest .07481–.07687. Across all 15 relationships, median schedule range changes from .04299 to .00433 (old) and .04169 to .00659 (latest). At 1000 draws, maximum range .01236 and .01343, respectively. Three fixed schedules are a diagnostic, not a proof of Monte Carlo convergence; all estimates retained. For future production, use stable cell/taxon keyed priority and sufficient preregistered repetitions, with convergence checks independent of significance.
