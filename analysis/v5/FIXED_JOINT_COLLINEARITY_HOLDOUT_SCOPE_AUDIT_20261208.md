# Fixed matched joint probability comparisons: preprocessing and validation-scope audit (2026-12-08)

## Completed outcome-independent diagnostic
154,484 native observations, 242 accepted taxa, 393,656 individually complete heads, complete date and nine authenticated environmental axes. Exact fractional 27-category response sums to one for each observation, matches the nine archived marginal frequencies within 1e-12. Same historical native category cutpoints; equal photos within observation and equal heads within photo. All four models use identical support/folds, two fixed Wendland supports 2000/900 km, accepted-taxon and historical section terms, observer intercepts, seasonal sin/cos/daylength and year/source-photo-count terms. Training weights equal taxa and then observers within taxon; not a detection correction. Environment terms act on marginal category contrasts; three pair-interaction scores have common baseline hierarchy and spatial terms. No environment-dependent interactions at this stage. Unit ridge on all coefficients, fractional-response multinomial cross entropy, exact normalized softmax. Sections are not a molecular phylogeny. Full phylogenetic/diversity/detection modules remain unimplemented.

Environmental standardization learned in each training fold using equal training-taxon weights. Taxon predictor means on the entire sampled covariate support (transductive; no heldout outcomes). Seasonal/observation scales also fold-specific. M0 baseline; M5 legacy; M7 seven-axis orthonormal shared directions (annual rain/GSP sum, mean temp/VPD sum, radiation, temperature and precipitation seasonality, wind, NPP); M9 all nine. M7 uses the positive shared pair direction of standardized variables without additional rescaling (fixed after predictor-only collinearity audit); M9 retains the discarded contrast directions, equivalent orthogonal rotation with common isotropic ridge. Never infer causal conditional coefficients from shrinkage. No outcome-based variable removal.

Maximum VIF in the actual training covariate designs:
| Fold | Level | M5 | M7 | M9 |
|---|---|---:|---:|---:|
| 0 | within | 1.26 | 1.43 | 9.12 |
| 1 | within | 1.22 | 1.47 | 10.41 |
| 2 | within | 1.30 | 1.46 | 11.41 |
| 0 | among | 3.11 | 4.02 | 29.39 |
| 1 | among | 2.02 | 3.81 | 38.33 |
| 2 | among | 2.04 | 2.88 | 30.67 |

These are descriptive VIFs of environmental predictor coordinates, not of the complete spatial/section/observer design. Among-taxon means retain transductive sampled climate support. Seven-axis compression demonstrably lowers VIF but does not establish better predictive performance.

## Geographic holdout mixes geographic and taxonomic extrapolation
| Fold | Test records | Train taxa | Test taxa | Unseen test taxa | Unseen test records | Fraction of test taxon-equal weight unseen |
|---|---:|---:|---:|---:|---:|---:|
| 0 | 51574 | 174 | 130 | 68 | 4990 | .682494 |
| 1 | 51225 | 204 | 107 | 38 | 1142 | .608276 |
| 2 | 51685 | 190 | 113 | 52 | 1695 | .650864 |

Scope split is determined from training/test membership, independent of outcomes. The equal-taxon score weights each observation by reciprocal full common-cohort taxon size, retained within test scopes; not equal weighting of each taxon within each particular fold. New-observer subset only tests observers absent from the corresponding training partition; not a new observer-purged fit. Report all, known taxa, unseen taxa, new observers, known taxa/new observers separately. Unknown taxa predictions use sampled taxon covariate means and possibly known historical section; not fully prospective new-species predictions. Fraction outside any individual training covariate min/max is small (M9 61,27,10 records), but this is NOT multivariate support or a transferability guarantee.

## Reanalysis of previously certified seasonal squared-loss diagnostics (no new fit)
Original date-complete cohort 155208 observations, 242 taxa. Known taxon test 147265 records / 84 taxa; unseen 7943 / 158 taxa; known taxon and absent training observer 99938 / 84 taxa. The full previous 18 numerical certificates retained. Same heldout head distributions and old predictions, new evaluation scopes only; not new nine-axis multinomial result.

Species-equal Brier improvement (reference minus added model):
| Scope | Trait | Historical five axes vs space | Season added to five |
|---|---|---|---|
| known | angle | -.002517 [-.007072,.003972] | -.007162 [-.012529,-.002903] |
| known | chroma | -.000107 [-.007038,.006859] | -.005472 [-.012557,.000603] |
| known | outline | +.001423 [-.004243,.007640] | -.007716 [-.011429,-.003538] |
| unseen | angle | -.005157 [-.009587,-.000220] | -.004938 [-.011796,.001757] |
| unseen | chroma | +.003605 [-.025287,.038625] | -.013073 [-.024523,-.003990] |
| unseen | outline | -.006943 [-.014248,.001252] | -.004250 [-.011780,.002719] |
| known/new observer | chroma | -.001702 [-.009919,.007090] | -.003332 [-.012674,.003904] |

Conditional 999 geographic-block resamples, pointwise, no refits or formal tests of scope differences. Splitting known/unseen species does not rescue general seasonal predictive benefit. Record-weighted positive chroma season result from earlier audit remains valid for its different target. Negative prediction gain is not absence of seasonal biological variation.

Outputs: azami_fixed_joint_training_collinearity.csv (189 rows), azami_fixed_joint_holdout_support.csv (9 rows), azami_season_validation_known_unseen_taxa.csv (216 rows). No raw records exported. New M0/M5/M7/M9 fits remain separate from this completed predictor and earlier-prediction audit; compare only after original-coordinate objective-gap certificate <=1e-4 per observation. Exact analytic gradient/Hessian checked synthetically. Initial Newton preconditioner exceeded execution slice; block then full Gram variants reduced objective but expensive CG and ill-conditioning. Diagonal-preconditioned L-BFGS restarted from objective-reducing checkpoints; optimization methods change, not likelihood, prior, sampling weights or certification gate. Keep incomplete fits explicitly provisional. Main and V14.3 unchanged.
