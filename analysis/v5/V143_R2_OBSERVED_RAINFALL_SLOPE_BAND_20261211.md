# Conditional BIO15 slope across observed rainfall support (2026-12-11)

Independent aggregate-only calculation, no new regression or raw-data access. PR263 ZIP SHA256 c796344983072a297576ba3eaba261b6985cb90fe8fd020c69a8a066b34faf6a and PR268 ZIP SHA256 d321cdac01b5c6492b4ecad9c7387e05b7c5f3fd52c65033e573f5f841eb339a, all CRCs pass. The independent PR268 auditor also rechecked all156 point intervals/P values and covariance blocks. Use the actual archived unweighted regional-cell rainfall quantiles, not the illustrative +/-1 SD levels. Within each grain and model, slope at annual rainfall p is b_BIO15+p*b_product, holding other predictors (including D3 for the seven-column model) fixed. Conditional 95% simultaneous band is b(p) +/- sqrt(chi-square_2(.95))*sqrt([1,p] V [1,p]'), with V the relevant 2x2 block of the actual fixed-Matern joint covariance. This is a nominal model-based confidence ellipse projection across rainfall levels, not familywise control over the research project, independent confirmation, or a crossed-geography band.

| Grain | Quantile | Annual rainfall z | Six-variable slope | Six-variable simultaneous 95% | Seven-variable slope | Seven-variable simultaneous 95% |
|---|---:|---:|---:|---|---:|---|
|1|.2|-.808924|.267147|[.109167,.425127]|.272552|[.114139,.430964]|
|1|.5|-.512123|.238424|[.091808,.385040]|.242389|[.095503,.389276]|
|1|.8|+.185319|.170930|[.014098,.327762]|.171511|[.014665,.328357]|
|5|.2|-.774659|.266773|[.037487,.496060]|.257953|[.032623,.483282]|
|5|.5|-.438056|.239465|[.030558,.448371]|.232899|[.026859,.438939]|
|5|.8|+.299386|.179635|[-.031543,.390814]|.178011|[-.032662,.388685]|

The lower band is a linear function minus a covariance norm and hence concave; positive endpoint lower bounds imply positivity throughout the intervening interval at 1°. At 5° the high-rain endpoint includes zero, but the pointwise high-rain interval is positive in both models. Actual low-minus-high slope difference in seven-predictor model: 1° +.101040 (conditional pointwise 95% approximately [-.000561,.202641]), 5° +.079941 [-.057269,.217152]. Six-predictor analogues +.096218 [-.005114,.197549] and +.087138 [-.051291,.225567]. These are rescalings of the same product contrast, not new tests. No proof of moderation; no claim of dry-only association or equivalence.

PR263 joint support has all nine rain-by-seasonality tercile strata represented at both grains. Stratum-level support is descriptive and does not guarantee joint covariate support at every evaluation point. Because the rainfall quantiles are based on the actual cells and the standardization is equal-taxon weighted, the median is not necessarily z=0, and the quantile labels refer to within-grain relative rainfall rather than physical aridity classes.

Interpretation: a broad positive regional BIO15-chroma association, with a descriptively steeper slope at lower rainfall; D3 adjustment does not change that pattern. Neither dry specificity nor a water-stress explanation is established. Preserve original geographic sensitivities and historical multiplicity limitations. No new predictor/window search, no alteration of frozen R2 or Part II. PR269 annual/seasonal component fit still in progress at verification; no new component outcome claimed.
