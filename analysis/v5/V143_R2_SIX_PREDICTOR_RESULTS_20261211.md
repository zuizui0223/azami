# V14.3 R2 six-predictor candidate — verified outcome and manuscript handoff (2026-12-11)

## Status and provenance

Author-directed direct extension of adopted PR207 R2. Run [48701369821](https://github.com/zuizui0223/azami/actions/runs/48701369821), job 149701526046 SUCCESS. Actual ZIP16481686793 SHA256 9bf8a6719ea6dd12c2318d8f4ea28b17fed527f2319db560273e3b5ea2372ea5, all five CRCs passed. 66 coefficient rows, 30 paired coefficient changes, 726 joint covariance entries and 2 support rows. Independent join to actual PR263 ZIP (SHA256 c796344983072a297576ba3eaba261b6985cb90fe8fd020c69a8a066b34faf6a) matched all 66 coefficients to max absolute difference 2.082e-16. All 30 historical coefficients/SE/normal intervals/three covariance contributions passed replay. Six 11×11 covariance matrices symmetric, minimum eigenvalue -1.36e-16 (roundoff, expected singularity from nested projections). No new covariance estimation. Original cohort, grid, draws, pair graph, scales, weights, R1/R3/R4 and adopted main unchanged.

## Candidate Methods (English)

We additionally evaluated precipitation moderation in the same regional projection by including the product of standardized annual precipitation and standardized precipitation seasonality as a sixth predictor, retaining the five original climatic main terms. The product was computed for each regional endpoint before within-pair centering; it was not separately standardized. All original climate-based pair eligibility rules, sampling draws and weights remained unchanged. We propagated the original fitted taxon/known-section and within-taxon Matérn (3/2) Vecchia15 covariance through both linear projections, including their cross-covariance, to quantify paired changes in coefficients. Covariance ratios, ranges and the original five climate random-slope columns were held fixed, rather than refitting a six-predictor covariance model or introducing a random interaction slope. Thus, this analysis is a post hoc same-covariance extension, not an independent test. The original Holm30 assessment and prior crossed taxon/geographic-block intervals were retained. Six additional product coefficients were evaluated with pointwise and nominal Bonferroni family intervals.

## Candidate Results (English)

Adding the precipitation product retained the five original pointwise associations under the fitted regional covariance: annual precipitation–angle and precipitation seasonality–chroma at both grains, and radiation–angle at 1°. The precipitation-seasonality slope for chroma at standardized annual precipitation zero remained positive (1°: 0.189 [0.069, 0.308]; 5°: 0.204 [0.042, 0.366]). The precipitation product itself was negative for chroma at both grains (1°: −0.097 [−0.199, 0.005]; 5°: −0.081 [−0.210, 0.048]) but neither interval excluded zero, and no product coefficient was supported by either nominal family intervals or crossed geographic-block resampling. All 30 paired main-coefficient difference intervals included zero (largest absolute point change 0.02633). The 1° rain–angle crossed interval now just excludes zero [0.000845, 0.271172], but the 5° interval still includes zero and the result is not independent confirmation. We found no robust evidence that the regional climatic associations depend on the precipitation product. The original Holm30 non-support remains applicable to the original tests; it does not constitute a new multiplicity assessment of all 36 extended coefficients.

## Complete candidate table

Point estimates and conditional pointwise 95% intervals; 1° primary display and 5° coarse sensitivity. Larger image angle is more downward in the image plane. In the extended model the rain main slope is at standardized seasonality zero and the seasonality main slope at standardized rain zero.

| Trait | Predictor | 1° | 5° |
|---|---|---|---|
| Angle | Annual precipitation | +.129047 [.015226,.242868] | +.183979 [.001961,.365998] |
| Angle | Mean temperature | -.116746 [-.274902,.041410] | +.099898 [-.153319,.353114] |
| Angle | Radiation | -.184231 [-.337854,-.030608] | -.034676 [-.257915,.188564] |
| Angle | Temperature seasonality | -.061563 [-.205828,.082702] | +.164772 [-.041774,.371318] |
| Angle | Precipitation seasonality | -.039397 [-.153175,.074381] | +.007339 [-.152482,.167160] |
| Angle | Precipitation product | +.044040 [-.049665,.137746] | +.064698 [-.064700,.194096] |
| Chroma | Annual precipitation | +.000648 [-.120827,.122124] | +.081360 [-.089375,.252096] |
| Chroma | Mean temperature | -.029546 [-.185244,.126152] | -.133527 [-.372029,.104975] |
| Chroma | Radiation | -.103380 [-.259430,.052670] | -.135844 [-.341096,.069409] |
| Chroma | Temperature seasonality | +.098190 [-.052183,.248562] | -.075051 [-.269676,.119575] |
| Chroma | Precipitation seasonality | +.188864 [.069465,.308263] | +.203925 [.042165,.365684] |
| Chroma | Precipitation product | -.096775 [-.198691,.005141] | -.081131 [-.210014,.047753] |
| Outline | Annual precipitation | +.049173 [-.060945,.159292] | +.095151 [-.143035,.333337] |
| Outline | Mean temperature | +.059180 [-.098261,.216622] | +.020816 [-.305086,.346717] |
| Outline | Radiation | -.053189 [-.204484,.098105] | -.056087 [-.337509,.225336] |
| Outline | Temperature seasonality | +.115798 [-.026596,.258191] | -.042981 [-.311697,.225736] |
| Outline | Precipitation seasonality | +.039561 [-.069455,.148578] | +.144879 [-.071787,.361545] |
| Outline | Precipitation product | -.051247 [-.143513,.041019] | -.010487 [-.185682,.164707] |

## Interpretation and disposition

At original standardized annual rain -1, 0, +1, the model-based chroma seasonality derivatives at 1° are .285638 [.149996,.421280], .188864 [.069465,.308263], .092089 [-.083659,.267837]; at 5° .285056 [.085948,.484163], .203925 [.042165,.365684], .122794 [-.091473,.337061]. Computed from the actual joint coefficient covariance, not independent pointwise fits. These are algebraic illustrations on each grain's original scale, not a test of point-level common climate support. Difference of slopes is uncertain (the interaction interval includes zero); significance at one condition but not another does not imply a significant contrast. No mechanism or selection claim. No further predictor search.

Author requests a direct six-variable R2 candidate, so this handoff incorporates all six columns in one model, rather than presenting the V18 component analyses as the adopted R2. R1 and Part II unchanged. Original adopted five-variable record and adverse M3/V18 results remain archived. The extension can be included as a transparent null moderation test in the R2 section if desired, but no statistical evidence establishes a need to replace the simpler additive model. This is a review-ready textual/table handoff, not an edit of the Word manuscript or merge to main. 
