# V14.8 Part I: direct raw-trait distance and raw-response spatial FGLS (2026-12-08)

## Scope
Implement the author's requested correction to V14.7: do not smooth the response before estimating the ecological relationship. Retain the authenticated same-head input, five climate predictors, three traits, legacy numerical standardization, fixed V14.7 seed 20261208, 32 draws of 12 distinct coordinates/taxon, climate-only pair eligibility, equal taxon/pair weighting. 153496 observations/80 taxa. No new ecological endpoints, no fixed bandwidth and no Part II. Do not interpret this local observation-location target as the historical regional median target.

## R1
Use raw joint Euclidean and three marginal absolute distances. Total contrast = mean all distances minus mean climate analogue distances, with positive and negative directions retained. Geographic-matched contrast = nearest nonanalogue minus analogue, log(1+great-circle km/100) caliper log(1.25), reusable controls, >=2 matched analogue dyads per group; matched sets use shared endpoint weights. The original V14.7 raw point estimates reproduced at absolute tolerance 1e-10. 399 shared positive exponential taxon-node, 20-degree geographic-block and global observer multipliers (35 blocks, 9996 observers among the selected anchors); repeated anchors and matched controls share weights. These are pointwise conditional multiplier intervals, not calibrated spatial-null significance tests, not full observer sampling models. Fixed climate masks, coordinates and controls. Mean support: within total 69.8125 groups/4607.625 dyads, geographic matched 68.84375/1736.15625; among total 182.75/26316, geographic matched 182.15625/2765.90625.

| Joint distance | Estimate | Conditional 95% interval |
|---|---:|---|
| Within total | .002866 | [-.018257,.027589] |
| Within geography matched | -.021862 | [-.095781,.054395] |
| Among total | -.017148 | [-.090640,.050695] |
| Among geography matched | -.040459 | [-.116000,.042837] |

All 16 R1 intervals include zero. No general direction identified; not an equivalence result or a refutation of a different regional estimand.

## R2
Original signed within-taxon-pair centred five-axis regression on raw responses. Use exact identity of pair-centred covariance of Cartesian differences with sum of two within-taxon anchor moments. Iterated feasible GLS: estimate a shared trait-specific single-component Matérn 3/2 chord-distance length and nonnegative taxon-specific spatial, observer and nugget components by full-cohort residual moment profile, then estimate all 15 coefficients directly on observed responses, trace-normalizing intercept-profiled precision to preserve equal pair mass. Repeat to maximum absolute change <1e-4, achieved in 2 iterations (5.62843e-5). This is an alternating estimating-equation approximation, not full joint likelihood or an independent dyad likelihood. Final lengths angle .316228 km, chroma .261016 km, outline 10000 km (upper profile bound). Outline covariance length not identified. No pre-smoothing, no fixed-distance spatial averaging.
Same 399 shared multipliers and fixed fitted covariance: conditional pointwise intervals for OLS, FGLS and their paired differences; all 15 coefficients retained.

| Original focal association | Raw OLS | Raw FGLS | FGLS minus OLS |
|---|---|---|---|
| Annual rain-angle | .007152 [-.105862,.130905] | .010199 [-.098853,.133655] | .003047 [-.003165,.009355] |
| BIO15-chroma | .087479 [-.080092,.233589] | .088124 [-.075054,.232828] | .000644 [-.006303,.011252] |

The paired FGLS-minus-OLS intervals all include zero. Mean temperature/chroma retains a nominal pointwise negative interval (FGLS -.149389 [-.259890,-.015391]), not a new discovery or multiplicity-adjusted confirmation. No positive-sign selection.

## R2 full-observation sensitivity
Average the original 32 draw pair-participation masses, keep every observation in contributing taxa (150674/71). Exact centred raw moments; Vecchia-style conditional residual covariance with outcome-blind random ordering, 12 earlier nearest observations and up to 4 additional earlier same-observer observations. Same trace normalization, correcting for n-1 versus n to recover original all-observation covariance moments under identity covariance. Alternate full-source residual profile and coefficient estimation; 3 iterations converge (1.1124e-5). Final lengths .261016/.261016/.681292 km; the anchor-based outline upper-bound result is not stable. Synthetic full-predecessor test agrees with dense inverse covariance to 1e-10 and identity moment test passes. This sensitivity changes location integration from sampled anchors to all records, and is point estimates only, no new uncertainty.

| Original focal association | Full-observation OLS | Full-observation FGLS |
|---|---:|---:|
| Annual rain-angle | .005032 | .014117 |
| BIO15-chroma | .071692 | .070433 |

Thus the prior field-then-regress attenuation is avoided, but the local association remains weak/uncertain. Spatial conditioning is not the reason that this target differs from the historical regional median estimates. No causal or evolutionary interpretation. No additional scale selected to recover effects.

## Reproducibility and decision
Aggregate data tables are in analysis/v5/results/v148_direct_spatial/. Exact local executed scripts and receipts in azami_v148_direct_spatial_results.zip (18309 bytes; CRC verified; SHA256 62880e6a497ad7d371c992751a29cc9ad8073a879d397080d37ff6b57ed3381d). Script SHA256 v148_direct_spatial.py 39ccd70aec40d9bf315a0a359fe00b2ed6afa176f187ad902ef40a1cad5be102; v148_allpoint.py c4d9f055cb49a15eb4989566ab1bc4d1db0918f1fd6fc293f55251482fe1ffce; v147_single_field.py 0e68f15974c9ec6dbaeed21851465984c28df473bb7d6ac50c0125b4ebfcfb4b. Archive needs existing authenticated private input; no coordinates, IDs, private data, keys or checkpoint arrays exported.
V14.8 replaces V14.7 two-stage field predictions as the direct observed-location analysis, not the validated replacement of the historical regional target. Full-source coefficient uncertainty with covariance refitting and R1 calibrated spatial-null/measurement diagnostics remain unresolved. Keep historical regional estimates and continuous regional sensitivity separately identified. Do not tune the model for significance. Main and manuscript unchanged; Part II not started.
