# V14.3 R2 climatic water deficit — completed matched analysis (2026-12-11)

## Verification
Run [48705928377](https://github.com/zuizui0223/azami/actions/runs/48705928377), job 149716987160 SUCCESS. Actual aggregate ZIP 16482634872 SHA256 d321cdac01b5c6492b4ecad9c7387e05b7c5f3fd52c65033e573f5f841eb339a, all eight CRCs passed. Receipt V143_R2_WATER_DEFICIT_MATCHED_COMPLETE. All 24 monthly source hashes/coverage and PR267 reference gates passed. 156 coefficients, 72 paired differences, 2028 joint covariance entries, four support rows, 24 climate-structure rows. Independently reopened actual PR267 archive (SHA256 9bf8a6719ea6dd12c2318d8f4ea28b17fed527f2319db560273e3b5ea2372ea5, CRCs pass), original-cell 36 six-predictor coefficients agree to 1.11e-16, Matérn lower bounds 1.95e-16, crossed lower bounds 3.89e-16. Original-cell D3 median from 157821/157822 valid observations; complete-case analysis drops exactly one photo. All original 7117/814 regional cells, 63/31 taxa and all 24 original pair graphs unchanged; one cell's medians and coordinates change per grain. All 1999 replicates identifiable in every design. Maximum absolute coefficient difference across variants 7.976e-6. No imputation. Both retain original scales and fixed original regional Matérn/Vecchia covariance and five random climate slopes; no new covariance fit.

## Primary hypothesis: D3 and chroma
| Grain | D3 beta | Conditional 95% | Nominal p | Crossed geography interval |
|---|---:|---|---:|---|
| 1° | +.085817 | [-.045433,.217067] | .200013 | [-.023005,.203632] |
| 5° | -.056601 | [-.202911,.089710] | .448322 | [-.204746,.099194] |

No robust positive partial association. D3 is a three-month sum of positive monthly PET minus precipitation deficits, based on 1981–2010 normals and observation month, NOT plant water status, actual weather, soil moisture or verified anthesis duration.

## Chroma coefficient changes, 6 to 7 predictors
| Grain | Predictor | Before | After | Paired change 95% (conditional) | Paired change 95% (crossed) |
|---|---|---:|---:|---|---|
| 1° | annual rain | .000648 | .026624 | [-.013752,.065703] | [-.006739,.080973] |
| 1° | BIO15 | .188864 | .190344 | [-.000784,.003745] | [-.011889,.021663] |
| 1° | P x S | -.096775 | -.101625 | [-.012269,.002568] | [-.021322,.009883] |
| 5° | annual rain | .081360 | .050678 | [-.109995,.048630] | [-.121338,.055273] |
| 5° | BIO15 | .203925 | .200295 | [-.013014,.005753] | [-.025792,.017663] |
| 5° | P x S | -.081131 | -.074430 | [-.010620,.024022] | [-.014051,.041096] |

After adjusting for D3, BIO15 remains positive, 1° conditional [.070902,.309787], crossed [.040851,.317698]; 5° conditional [.039628,.360961], crossed [.018835,.327390]. No material attenuation. Product remains unsupported (1° pointwise p=.051274, 5° .253483). Do not use post hoc one-sided tests or select a window. No evidence here that D3 explains the observed seasonal association or its suggested moderation.

## Actual aggregate joint covariance: conditional slopes before and after D3
At original standardized annual rain -1, 0, +1, and holding D3 fixed in the expanded model (algebraic derivatives, not separate cohorts or proof of climate common support):
| Grain | P z | Before | After | After conditional 95% | Paired change 95% |
|---|---:|---:|---:|---|---|
|1|-1|.285638|.291970|[.155899,.428041]|[-.003352,.016015]|
|1|0|.188864|.190344|[.070902,.309787]|[-.000784,.003745]|
|1|+1|.092089|.088719|[-.087071,.264509]|[-.008524,.001784]|
|5|-1|.285056|.274725|[.079298,.470152]|[-.037035,.016374]|
|5|0|.203925|.200295|[.039628,.360961]|[-.013014,.005753]|
|5|+1|.122794|.125864|[-.088787,.340516]|[-.004867,.011008]|

Low-rain slopes positive pointwise, dry-minus-wet contrast still uncertain because the interaction intervals include zero. All paired changes include zero; do not mistake the dry/wet difference in individual p values for an interaction.

## Why the seasonal coefficient changes little: exact projection identity
Under the same weighted endpoint design, beta6 - beta7_first6 = gamma * beta_D3, where gamma is the auxiliary weighted partial regression of D3 on the six original columns. Recovered gamma independently from all three observed trait fits; maximum disagreement 2.44e-14 at 1°, 2.00e-15 at 5°. This is an algebraic diagnostic, not a newly fitted causal mediation model.
| Predictor | gamma 1° | gamma 5° |
|---|---:|---:|
| Annual rainfall | -.302686 | -.542084 |
| Mean temperature | .295732 | .304662 |
| Radiation | .325831 | .434378 |
| Temperature seasonality | .234145 | .227699 |
| Precipitation seasonality | -.017254 | -.064134 |
| Rainfall x seasonality | .056524 | .118385 |

Raw equal-taxon D3/BIO15 correlations .362085/.376975, original weighted within-projection marginal correlations .110693/.139736; partial gamma near zero after the other five original columns. D3 tracks rainfall and radiation more strongly in this specification. This clarifies the small attenuation without asserting physiological mechanisms.

## Secondary observation: angle
D3 beta 1° -.147005, conditional [-.278937,-.015072], nominal p=.028972, crossed [-.290693,-.001771]. 5° -.057481, conditional [-.234562,.119599], p=.524637, crossed [-.310998,.171122]. Higher D3 corresponds to smaller image angle (more upward image-relative display), not validated physical inclination. 1° annual rain beta .129047→.084551 (paired delta -.044496, crossed [-.096301,-.000499]); radiation -.184231→-.136332 (delta +.047899, crossed [.000617,.120771]). Both adjusted main-effect conditional intervals include zero. These are exploratory, not independent tests, not multiplicity-controlled confirmation and not proof of a protection/presentation or water-balance mechanism. The 5° change intervals include zero. Outline D3 unsupported at both grains.

## Disposition
The main chroma water-deficit hypothesis is not supported in this prespecified extension. Keep the negative result; the original seasonal chroma association remains exploratory and relatively stable. Do not present climatic water deficit as a demonstrated explanation for colour or promote the secondary angle observation to primary evidence. This does not exclude physiological drought effects at other times or scales; the proxy and trait measurements have limitations. Recommend the original adopted R2 remain unchanged, 6/7-predictor results as linked supplementary sensitivity, no additional predictor/window search to chase significance. No main/Word manuscript/R1/Part II change.
