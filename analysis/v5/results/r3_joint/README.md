# Joint spatial location and scale in introduced thistles

[Run 49949660293](https://github.com/zuizui0223/azami/actions/runs/49949660293), 2894e1de93dfa750aba2d9447d77e6b463c92a93. Artifact 17069515817, verified SHA256 a54fea71d6912a2839026332e32b09a264ab88cd7a77b96da2c8715394365e9a. Run verify.py to reproduce summary.csv and audit all 192 source rows.

## Findings

In introduced C. vulgare (38,762 observations), predicted mean differences between 20° regions accounted for 0.60% of fitted total variance across three standardized traits. Differences in fitted means within regions accounted for 0.54%, leaving 98.87% as conditional variation. In C. arvense (37,644 observations), the corresponding estimates were 0.18%, 0.34% and 99.48%. These are model-based fractions at sampled locations. Conditional variation includes photography, measurement, stage and unresolved geography. It cannot be assigned to within-population biological variation alone.

CV conditional variance summed across axes was 3.154 in the low-rarity half versus 3.063 in the high-rarity half of regions. Between-region mean variance was 0.0228 versus 0.0173. There was no supported increase in log variance with climatic rarity. The CV mean image angle decreased with climatic rarity at 300 km (−0.066 native SD per SD, Holm .00081). At 600 km the sign persisted but Holm P rose to .079. Modeled bee taxonomic dissimilarity predicted lower CV angle variance at 300 km (log slope −.0475, Holm .0126), with weaker support at 600 km (−.0215, Holm 1). No inference of functional replacement or selection.

## Estimands and diagnostics

Same introduced observations and predictor definitions as [the prior photo analysis](../r3_field/README.md). Fit each axis separately by joint Gaussian penalized likelihood. Mean and log variance each have their own coefficients for 20° indicators, radial basis functions on Earth chord distance (300 or 600 km, up to 120 centres), standardized continuous climate rarity, predicted taxonomic turnover, ITD distance and ITD coverage. Each observer has equal total weight. Penalty coefficients 5 for spatial terms, .01 for predictors. Approximate 20° cluster sandwich t intervals conditional on penalties, 14 or 20 clusters. Holm by field and bandwidth over 18 tests. Treat estimates as exploratory given few regions, spatial confounding and shrinkage.

Partition = weighted variance of region-average fitted means + average within-region variance of fitted means + average fitted conditional variance. Sum marginal variances, without estimating covariances. Reaggregate predictions to 10° and 5° without refitting. Low/high summaries split within 20° blocks at the weighted climate rank midpoint and describe observed covariate mixtures. inferential slopes use all continuous ranks. Shares have no bootstrap intervals.

Five observer folds compare log predictive density against a homoscedastic model with the same mean design. At 300 km CV gains were −.000625, +.000300 and −.002689 nats per observation for angle, chroma and outline. Mean standardized squared errors were 1.016–1.032. No consistent predictive advantage. These checks address new observers, not spatial transfer. The previous +46% described differences among cell medians. Its denominator and climate data differ, so no unique attribution to aggregation is possible.
