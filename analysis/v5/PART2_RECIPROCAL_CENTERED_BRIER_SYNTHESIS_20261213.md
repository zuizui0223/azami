# Part II — reciprocal conditional transfer: centered-error and climate-core synthesis (2026-12-13 JST)

## Sources and actual independent aggregate reanalysis
PR303 reciprocal run 49055769045, all six jobs SUCCESS, original artifact IDs 16651921414/16651896340/16651731434/16651607305/16651298274/16651237199. Reopened actual six archives and matched published SHA256, all36 members CRC checked. All 2430 original prediction rows, 2916 paired contrasts, 72 record-weighted core partitions; 23274 numerical identities, max discrepancy 4.244e-14. All four derived files byte-identical on local rerun. No independent raw fitting, no additional source access, no new predictors. Source report: PR303 analysis/v5/PART2_FOREST_RECIPROCAL_VERIFIED_RESULTS_20261213.md at 210861793eba71e1fd77c069a25a0359e9b91ad0.

For a binary endpoint with observed Y, predicted probability p, signed gap g=E(Y-p), Brier=E[(Y-p)^2]=g^2+Var(Y-p). Compare the other-range forest after training-prior ratio recalibration (base) to same-range forest (new) on the identical target records. Decompose gain = base Brier minus new Brier into squared mean-gap reduction and centered residual variance reduction. This is an exact aggregate identity, not a fitted intercept model or a test of conditional equality. No inference interval for centered contribution is recoverable from published summary intervals. Prior correction is label-shift-based, not arbitrary frequency/odds alignment. Keep all six endpoints, scopes and comparisons.

## CV high20 chroma, bilateral support
| Target | Weighting | Brier gain | Squared mean-gap gain | Centered gain | Centered share |
|---|---|---:|---:|---:|---:|
| introduced | record | .007150 | .002206 | .004944 | 69.15% |
| introduced | observer | .007092 | .002437 | .004655 | 65.64% |
| introduced | equal depth | .004471 | .001830 | .002641 | 59.07% |
| native holdout | record | .003745 | .001356 | .002389 | 63.80% |
| native holdout | observer | .002178 | .001241 | .000937 | 43.02% |
| native holdout | equal depth | .001970 | .000793 | .001177 | 59.75% |

All six total Brier gain pointwise block intervals positive in original analysis; centered component point estimates positive all six, but intervals not available for components. CA introduced high-chroma centered gain negative all three (-.000396 to -.000072); CA native positive all three. No general all-trait mechanism.

## Core95 scope restriction
For CV introduced high-chroma, inside native occupied annual-climate HDR95 core, centered gains .005397/.005265/.003030 (record/observer/equal_depth); outside .000821/.000026/-.000139. All original exterior total Brier intervals include zero. In record-weighted bilateral supported 19761 records, 17502 inside and 2259 exterior. Exact total gain .007150 = .007009 inside contribution + .000141 exterior contribution, 98.03% inside (88.57% of supported records). Exact centered part also partitions into .004874 within-core-stratum and .000070 between-core-stratum centered contributions. Do not recombine observer-normalized scope statistics using record counts. All scopes, adverse endpoints, small support preserved.

## Implications for Part II
PR308 earlier supported high-chroma difference predominantly within measured climate/soil/vegetation categories, and compared to held-out native geography. PR303 adds distinct model-family evidence of range-specific predictive structure, not independent biological replication. High-chroma excess and low-chroma depletion should not be collapsed into a single directional response; native seasonal association partially reconstructs the low tail while high tail is not well reconstructed. The reciprocal high-tail predictive result occurs chiefly within already occupied native climate, NOT demonstrated specifically at entry into novel climates. Do not equate centered residual variance with pure environmental association, causal effects or genetic adaptation. Photographic selection, source ancestry, unmeasured microhabitat, phenology and differences in donor feature distributions remain unresolved. Core95 uses occupied climate, not physiological tolerance. New history/population-scale PR309 already running; do not start a competing predictor search.

## Reproducibility
Local audit script azami_reciprocal_centered_brier_audit.py SHA256 a846622b3bfeb853ff679dbd668d22d5d64a22ce4d05e74c41a2219de4f7bc62. All pairs CSV 725b16a2bb368d6cf4b2b2145e436a452b340756a7edd045121526a2ef94ae55; primary CSV f8002a9759dc301409be9965d470981e4824d8a447e3cc888048248ba9f0917d; core partitions 5050c68785cb70021f5f9617793fb5e60fb9b1af0eea255db1e58af795e8ec8a; receipt d91bbaa66500e0fedee8efd27317851896d8e82b9c8a8b435468dfb7948b05b7. Local files supplied in chat. Part I/main/manuscript unchanged.
