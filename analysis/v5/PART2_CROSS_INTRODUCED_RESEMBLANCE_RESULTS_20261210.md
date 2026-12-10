# Cross-introduced phenotype distribution resemblance — verified empirical result
2026-12-10 JST. PR220, fixed design d3539202, execution head 2728cc11b32bb3fed361bba2d6fa7143fb1c1f92. Run 48450467986 both species SUCCESS. Independent local aggregate checks, not independent biological validation or refit.
- CA artifact 16356972183 SHA256 d051e5780db37e598b7bcabc5c485e53ec5983799095891efc126e3d74aeb1d1
- CV artifact 16357015866 SHA256 a471255f4b8f6754c43019fde2b65763ac68c7320a4cad860a1617fa63990f4b
Actual ZIP hashes match API; ten members CRC pass. Per species 60 unique coefficient slots, 5 scope rows, 3 cohort rows, 2 omission rows; exact support/estimate row linkage, finite-interval gates, receipt and feature-half slope identity checked (max absolute error 5.01e-17). Source cohort CA native/introduced 45875/40577, CV30560/44077; raw eligible core95 exterior10182/13536. Split-observer units CA native275 (34702 records), introduced258 (35834 records); CV native228 (22219 records), introduced329 (38369 records). Exterior eligible CA68/7578, CV80/10445. No raw rows exported.

## Fixed joint endpoints
Coefficients are change in signed cross-fold squared kernel discrepancy per within-block-pair predictor SD. Intervals are conditional pointwise block-node bootstrap, not p-values or joint equivalence tests. Do not compare estimates across different support as formal contrasts.
| Species | Scope | Retained dyads | Blocks | Destination pairs | Climate beta [95% interval] | Geography beta [95% interval] |
|---|---|---:|---:|---:|---|---|
| CA | I-I cross destination | 1984 | 9 | 1 | +.00162427 (descriptive only) | +.00244366 (descriptive only) |
| CA | I-I same destination | 23065 | 8 | 1 | +.00065916 [-.00189224,.00276314] | -.00129376 [-.00553525,.00125216] |
| CA | N-N | 29858 | 10 | 3 | +.00031905 [-.00156069,.00148480] | +.00022585 [-.00086094,.00115999] |
| CA | N-I | 69632 | 19 | 4 | +.00100017 [-.00012886,.00206940] | +.00146128 [-.00025878,.00405943] |
| CA | I-I cross destination exterior | 0 | 0 | 0 | insufficient support | insufficient support |
| CV | I-I cross destination | 16209 | 14 | 6 | -.00055463 [-.00209520,.00092610] | -.00033441 [-.00255831,.00103583] |
| CV | I-I same destination | 26555 | 14 | 4 | +.00078371 [-.00216343,.00472981] | +.00086795 [-.00109483,.00488866] |
| CV | N-N | 20026 | 8 | 2 | -.00037992 [-.00131164,.00138518] | +.00028654 [-.00100709,.00202859] |
| CV | N-I | 73321 | 22 | 8 | +.00058393 [-.00032604,.00204143] | -.00006509 [-.00103250,.00078546] |
| CV | I-I cross destination exterior | 1086 | 8 | 3 | -.00052501 [-.00530825,.00130280] | -.00076546 [-.01589632,.00178341] |

CA primary only 2 destinations (1 destination pair, 8 strata, 256 units); fails preregistered-like design gate of >=2 destination-pair combinations for intervals. All eight estimable block omissions positive, but no destination omission estimable. Not generalizable or inferential. Core95 exterior comparison has zero retained dyads, not a zero estimated effect.
CV primary 4 destinations, 6 destination pairs, 69 strata, 323 units, 14 blocks; geographic range 3322.84–17853.89 km, median13546.01 km. All 399 draws valid. Joint climate beta negative and interval crosses zero; 13/14 block omissions and 4/4 destination omissions negative. No robust positive environmental resemblance. Both predictors uncertain. Exterior 77 units, 20 strata, 8 blocks, 3 destination pairs, 398/399 valid draws, both joint effects uncertain. Neither primary marginal endpoint has pointwise interval excluding zero in CV; native-native chroma climate beta -.005866 [-.013798,-.002828], geographic +.005766 [.001196,.019138] are secondary pointwise findings only, not new multiplicity-controlled claims. No joint outcome interval excludes zero in any estimated scope. Frequency half checks do not constitute independent replication.

## Interpretation and disposition
No robust evidence of positive environment-distance / phenotype-distribution-distance correspondence across introduced destinations under this fixed design. CA lacks broad destination replication, CV direction weakly negative and uncertain. Geography alone not established either. Within-block-pair estimand is not between-continent mean association; broad regional offsets removed. Prior regional atlas raw annual associations are sampling-depth sensitive (PART2_REGIONAL_ATLAS_DEPTH_DIAGNOSTIC_20261210.md). Retain both results, no retuning. R3 native repertoire sharing is distinct and unchanged; R4 candidate redistribution not established as repeatedly climate-associated across isolated destinations. True historical convergence, genetic standing variation, source histories, adaptation/fitness and common-garden effects unmeasured. Do not elevate secondary coefficient or separate sign into a new headline. No main/manuscript changes. Original run and all prior adverse results preserved.
