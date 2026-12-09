# R2 all three traits — complete marginal and matched verification (2026-12-09 JST)

Run 48253409165, source 6c2a479a39eb7e8e4d113dadf9a5d7a522fb97ec: angle job 148129116790, chroma 148129116914, outline 148129116529 all completed successfully. Matched run 48253929853 also successful. Actual four aggregate ZIPs downloaded, SHA256 checked against runner/API, CRC passed.

| Artifact | ID | SHA256 |
|---|---:|---|
| angle | 16260792161 | f255dd6d2931819a4c285680269416794ce34161396179828f8afa0cb20abf18 |
| chroma | 16261027104 | 1639eef200bb24fd04fe23cc61abe1488529608e2df99dc2670f6c807bbf7031 |
| outline | 16261140329 | 3c097dc0656a904f84078f38d28ed7f5c2c4a58f2b3080bb7b1d2f0b3e862a74 |
| matched | 16258594918 | 09cb98b13131d12d2d1ef3138151a2824f9bbf94f9754561d1eeafac45d8f2d0 |

Independent local aggregate verification checked all 600 model and 300 matched effect keys, 54 score rows, 324 calibration rows, 27 cutpoints, 36 certificates, 150 matched/model common keys and exact cutoff agreement (atol 1e-8), score subtraction and observed high-minus-low identities (atol 1e-10), all five matching gates and old PR197 replay. Max objective gaps per record angle 3.53520e-5, chroma 8.81595e-5, outline 8.54945e-5; all <=1e-4, conventional optimizer flags 11 true/25 false. No new refits or calibrated tests. The independently executed verification implements the frozen reporting comparison, not a claim that the separately committed script itself was executed. Local aggregate result bundle azami_PR200_R2_verified_results.zip, 106666 bytes, 11 members, CRC passed, SHA256 9c9648bb7a8e6e0be8bcae723d2b0fb99708b33c5a6f213088ceca34d46ccb1b.

## Main signed mean results (equal taxon, within / among)
| Climate | Angle | Chroma | Outline |
|---|---|---|---|
| annual rain | .042516 / .060395 | .043964 / -.151407 | .081707 / .026643 |
| mean temperature | .033460 / -.049127 | .002052 / .115886 | -.002262 / .034589 |
| radiation | -.039601 / .027214 | -.058809 / -.235226 | -.001633 / .031853 |
| temperature seasonality | .037392 / -.121455 | -.048332 / -.074188 | .098927 / .145978 |
| precipitation seasonality | .067105 / .061289 | .024071 / -.009261 | -.018353 / -.011872 |

All five predictors included, original common 157822/242 frame, identical PR197 spatial hierarchy. Separate scalar mean and ordinal distribution fits. Equal-taxon evaluation uses record-weighted training. Full-frame reference scaling/cutoffs transductive. No independent replication or measurement validation.

## Full distribution profiles, examples (q10 through q90)
Values are probability points per native climate SD. Equal taxon.
- Rain/angle within: .34,1.45,2.43,3.19,1.67,1.98,1.94,1.19,.49; among: 2.45,2.12,2.37,3.03,3.50,4.57,2.92,2.45,1.56. All nine point signs positive at both levels; within q20–80 and all among conditional envelopes exclude zero. PR197 fixed 90-degree event remains a separate result with refit uncertainty.
- Radiation/chroma within: .85,1.21,.89,.06,.02,-.81,-.98,-1.38,-1.12; among: -2.30,-3.30,-3.67,-6.72,-5.86,-8.12,-9.67,-8.79,-5.40. Among all nine negative across every fold and conditional envelopes exclude zero. Within signs suggest lower and upper tails may both decrease (q20 exceedance positive, q80 negative), not a demonstrated contraction or variance effect. Among annual rain/chroma q80 -5.76 pp/SD; among precipitation seasonality/chroma q80 +1.41 pp/SD but envelope crosses zero; original V14.3 regional BIO15 association not replaced.
- Temperature seasonality/outline within: .45,1.70,1.69,2.23,1.93,2.38,2.55,2.63,1.92; among: .46,.33,.04,.47,1.47,2.52,1.65,1.06,1.03. Within q20–90 and among q50–90 conditional envelopes exclude zero. Outline is measured numerical index, not a validated biological type.

All 900 rows preserved. Within equal-taxon model/matched 87/150 same point signs (angle 34/50, chroma 28/50, outline 25/50). The remaining 63 differ. Model conditional envelope excludes zero 45/150; matched 0/150. Sign counts descriptive, highly dependent across knots. Different estimands and support; no formal comparison of magnitude, no claim that among exceeds within from counts. Matched local retention 2.63–5.16% and median exposures .047–.212 native global SD. Both weights and all nulls retained.

## Prediction and limits
Across all 18 space-minus-all score contrasts (3 traits x 2 weights x 3 metrics), none has a positive interval excluding zero. Angle equal-taxon ordinal logloss worsens -.024977 [-.048900,-.003443]; outline record ordinal logloss worsens -.008168 [-.019482,-.001106]. Model associations are not established geographic predictive improvements. Conditional evaluation bands do not propagate parameter training uncertainty or constitute corrected significance. Strong descriptive patterns are not adoption gates. Refit of all-trait mean/ordinal models is not completed or launched; stop new specification search. PR197 199-refit, V14.3 original regional results, all matched nulls, V19 joint-distribution evidence, R1/R3/R4 and main remain unchanged. No causal/physical posture/pigment concentration or ancestral genetic claims.
