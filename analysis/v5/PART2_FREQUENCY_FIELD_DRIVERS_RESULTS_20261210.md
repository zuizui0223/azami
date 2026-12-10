# Full-range frequency field drivers — verified empirical results (2026-12-10 JST)
PR223. Fixed design 4eccc8aa; original execution 70968385b7b4c1c25b1512e08b25cc016dbbfb0b. Run 48456593399 both jobs SUCCESS. Actual locally mounted ZIPs verified:
- CA 16359033114, SHA256 6ce5c2ca2b504f97bc62501c008dc289a80c8e2ee699cebfab11829bd77bcd40
- CV 16360156452, SHA256 7e01927f8763c65dc101a3168c06d5f715145e15ed3cb3dfb6034bb29ad10414
Hashes match API; all 10 members CRC pass. 864 score rows, 126 frequency profiles, 72 fit diagnostics, 18 coverage rows; checked uniqueness, source count conservation, finite interval gates, marginal probability sums, 9-event Brier mean, all paired loss identities (max error 8.88e-16), and frequency delta/residual identities. Every required fit certified (max objective gap per effective cell CA 3.86648e-5, CV 9.66866e-5). This is independent verification of aggregates, not a re-fit or independent biological replication.

## Support
Full complete source CA native/introduced 45875/40577, CV 30560/44077. Both-range annual and observed-month exposure complete; no core95 filtering. Spatial + observer disjoint evaluation:
CA native 45750/17 distinct spatial blocks; introduced 39581/9 blocks (North America only; Australasia 939 records/2 total blocks excluded by training-support guard). CV native 30533/11 blocks, introduced 43910/21 blocks (Africa 2142, Australasia 3829, North America 35981, South America 1958; temperate Asia and Pacific not supported). All 399 conditional paired block draws valid for each scope. No species or hemisphere interaction inference; support differs.

## Prespecified joint log loss gains (positive favors added predictor)
| Species/scope | Region minus annual | Region minus monthly | Region minus space | Space minus space+annual | Space minus space+monthly | Annual minus monthly |
|---|---|---|---|---|---|---|
| CA native | -.034391 [-.055269,-.016681] | -.018194 [-.028793,-.007694] | -.011404 [-.016649,-.006249] | -.045818 [-.066740,-.027288] | -.017008 [-.027127,-.006426] | .016198 [-.001741,.036320] |
| CA introduced | -.062518 [-.118160,-.027308] | -.031074 [-.072667,-.008463] | -.017113 [-.023639,-.010811] | -.054235 [-.106861,-.021962] | -.020123 [-.053609,-.001127] | .031444 [.016898,.048120] |
| CV native | -.011883 [-.027813,.003533] | .023444 [.000363,.056355] | -.006447 [-.020113,.009983] | -.025436 [-.039115,-.012402] | .022210 [-.000408,.052094] | .035327 [.005512,.067537] |
| CV introduced | -.043947 [-.069766,-.016904] | .020205 [.006641,.033031] | -.004634 [-.015987,.006595] | -.044977 [-.069794,-.023985] | .016965 [.000741,.031415] | .064152 [.042900,.083207] |

Equal-range region-minus-monthly CA -.024634 [-.046443,-.010227], CV +.021824 [.007348,.041433]. Space-minus-space+monthly CA -.018565 [-.036385,-.005899], CV +.019587 [.004787,.038603]. Annual-minus-monthly CA +.023821 [.012550,.036315], CV +.049739 [.031579,.069381]. Better performance of the tested monthly 3-predictor specification than the annual 5-predictor specification is not a controlled comparison of temporal scale alone or per-variable causal contribution.
CV introduced region-minus-monthly joint Brier +.000489 [-.002207,.002691], marginal Brier +.001040 [.000041,.002168]; after space +.000212 [-.002635,.002624] and +.000934 [-.000182,.002079]. In CV low-chroma event Brier, monthly adds +.006980 [.002167,.012229] to region and +.006449 [.001852,.011613] to region+space; middle +.002852 and +.002820; high outline worsens -.001612 and -.001431 (both pointwise upper bounds negative). These are pre-specified secondary pointwise event diagnostics, not new multiple-testing-adjusted findings. CA no clear positive additional predictor effect on joint NLL. Preserve all 864 rows.

## Does better regional prediction reproduce the signed native–introduced frequency difference?
On identical held-out support and block weighting, percentage-point differences:
| Species/endpoint | Observed | Region | Region+monthly | Region+space+monthly |
|---|---:|---:|---:|---:|
| CA low chroma | -1.890 | -1.666 | -.286 | -2.033 |
| CA high chroma | +4.154 | +1.233 | +2.147 | +1.379 |
| CA high outline | -2.087 | -2.235 | -1.663 | -2.393 |
| CV low chroma | -3.755 | -3.987 | -2.759 | -2.384 |
| CV high chroma | +2.097 | +2.141 | +1.866 | +1.628 |
| CV high outline | -4.004 | -1.987 | -1.884 | -1.872 |

Mean absolute error of the nine aggregate frequency differences, pp (no uncertainty intervals; descriptive only): CA region 1.270963, annual 1.118992, monthly .918180, space 2.510907, space+annual 2.355226, space+monthly 1.899550; CV 1.049183, 1.287051, 1.152604, 1.314145, 1.572698, 1.544012. In CV the monthly model improves individual heldout frequency prediction, especially low chroma, but does not improve reconstruction of the nine aggregate signed differences over the region baseline, and attenuates the estimated low-tail deficit. Region intercepts are trained on both ranges, so a reproduced difference is NOT an explanation of its origin. Climate was centered within region, so between-region environmental composition and residual shift are not decomposed here.

## Decision
The observed-month climate specification carries additional predictive information in CV within supported regions and the annual specification does not; this is stronger than the prior raw unsigned regional-distance correlation, but an explicitly different estimand from earlier native-only transfer failures. CA additional joint NLL gains adverse (introduced inference North America only). No proven evolutionary convergence, adaptive effect, species difference or attribution of overall native–introduced shift. WorldClim monthly normals at photographed month are proxies, not measured flowering stage/weather; date/phenological phase and observation process remain alternative explanations. Next distinct question: on common full-range covariate support (not core95-selected), separate change of covariate composition from residual conditional difference using native-reference prediction with calibrated native holdouts; include calendar/season alternative or control, preserve unavailable support. No repeated driver tuning or promotion of a post hoc endpoint. Main/manuscript and prior R1–R4 unchanged.
