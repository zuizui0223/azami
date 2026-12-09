# R2 all-trait continuous-space marginal distribution audit — verified 2026-12-09

## Run and numerical validation
[48253409165](https://github.com/zuizui0223/azami/actions/runs/48253409165), source 6c2a479a39eb7e8e4d113dadf9a5d7a522fb97ec. All three jobs succeeded. Downloaded artifacts and independently matched SHA256 and ZIP CRC:
- angle 16260792161 f255dd6d2931819a4c285680269416794ce34161396179828f8afa0cb20abf18
- chroma 16261027104 1639eef200bb24fd04fe23cc61abe1488529608e2df99dc2670f6c807bbf7031
- outline 16261140329 3c097dc0656a904f84078f38d28ed7f5c2c4a58f2b3080bb7b1d2f0b3e862a74

Verified exact six-file schemas, common 157822 records/242 taxa and category counts, all 600 effect / 54 score / 324 calibration / 36 certificate / 27 threshold rows, unique planned keys, all 999 valid evaluation resamples, fold train+test accounting, probabilities in [0,1], monotonic predicted cumulative probabilities, all score difference identities to 1e-12. All 36 objective-gap-per-record certificates <= fixed 1e-4 threshold. Mean maximum 7.259087e-10; distribution maximum 8.815954e-5. Native optimizer-success flags 11/18 mean and 0/18 distribution: report these explicitly rather than saying all optimizers converged. The ridge-penalized strongly convex objective supplies the alternative fixed certificate; this is a bound on objective suboptimality, not a coefficient/derivative error guarantee. No adaptive tightening or replacement by more favorable fits.

## Equal-taxon continuous-mean slopes (common standardized units)
| Level | Climate | Angle | Chroma | Outline |
|---|---|---:|---:|---:|
| Within | Annual rain | .04251561 | .04396361 | .08170676 |
| Within | Mean temp | .03345996 | .00205154 | -.00226155 |
| Within | Radiation | -.03960098 | -.05880927 | -.00163342 |
| Within | Temp seasonality | .03739168 | -.04833225 | .09892663 |
| Within | Precip seasonality | .06710522 | .02407074 | -.01835271 |
| Among | Annual rain | .06039549 | -.15140693 | .02664310 |
| Among | Mean temp | -.04912723 | .11588628 | .03458950 |
| Among | Radiation | .02721432 | -.23522619 | .03185257 |
| Among | Temp seasonality | -.12145531 | -.07418800 | .14597788 |
| Among | Precip seasonality | .06128902 | -.00926117 | -.01187245 |

Among-taxon rain–angle and radiation–chroma signs agree with frozen V18. The equal-taxon among-radiation chroma exceedance derivative at q80 is -.08791 probability units per climate SD (pointwise conditional interval [-.10145,-.07363]); q20 -.03297 [-.03893,-.02749]. These are two illustrative knots of the nine-knot model, not separate discoveries or evidence of a linear probability effect everywhere. Within-radiation chroma q20 +.01210 and q80 -.01377 illustrate potential changes in distribution shape rather than a uniform translation. The complete curves remain in the artifacts. Intervals/bands resample evaluation weights only, not fitted parameters. Do not interpret a band excluding zero as confirmed ecological effect or select a favorable knot.

## Geographic holdout is the deciding limitation
Space-only minus all-five loss; positive means climate improves prediction. Equal-taxon results:
| Trait | Mean MSE difference [conditional interval] | Ordinal log loss difference | Ranked probability score difference |
|---|---|---|---|
| Angle | -.012639 [-.049125,.030277] | -.024977 [-.048900,-.003443] | -.001237 [-.004198,.001620] |
| Chroma | +.057228 [-.042960,.191305] | -.007347 [-.052823,.033654] | +.002063 [-.005547,.009894] |
| Outline | -.018879 [-.066789,.027416] | -.006591 [-.022074,.014419] | -.000496 [-.002105,.001237] |

0/18 paired loss-difference intervals entirely positive across all traits, both weights and three metrics. Two entirely negative: equal-taxon angle ordinal log loss and record-weighted outline ordinal log loss (-.008168 [-.019482,-.001106]). All 18 kept, no post-hoc selection. The model's descriptive gradients do not establish spatial transferability. Fixed 900/2000-km basis supports, full-data reference scales and deciles, training-record weights and held-out evaluation are distinct from V18's locked trait-specific Matérn model, V14.3 regional signed contrasts and PR197 absolute angle >90 degrees binary endpoint.

## R2 adoption
Use the signed V18 within/among coefficient matrix as the concise candidate R2 reporting route alongside R1 all-taxon overlap: this directly addresses trait-specific direction and hierarchy, not an attempt to choose a favorable significance result. Retain V14.3 original regional estimates and their full Holm family, V18 common-geography null sensitivity and the present completed PR200 marginal probability analysis in supporting evidence; the primary text must state geographic dependence/limited transferability. Do not replace the locked V18 or V14.3 estimates with evaluation-only probability bands. No new optimization or significance search. The user has not explicitly approved a replacement of V14.3 manuscript claims; this is a proposed reporting structure only. R1 Shapley chroma allocation is a statistical decomposition of overlap, not a signed climate effect; R2 does not prove adaptation or explain all of R1. PR198 native-to-introduced transfer failure also remains explicit. No change to R1, R3/R4, main, original manuscript, protected data or release.
