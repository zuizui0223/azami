# Variation within versus among recipient botanical regions — 2026-12-10 JST

Author asks to continue the Part I-compatible whole-head/module/isolated-distribution comparison. Main ongoing companion 48449297978 has passed source and synthetic tests, still computing; no aggregate yet. Do not rerun it or invent isolation results. This new result is exact post-processing of the already completed whole-head atlas, not another fitted model or density calculation.

## Evidence and computation
Actual mounted ZIP /mnt/data/github-actions-artifact-16354909785.zip, run 48447547976, SHA256 009e226a9260a428c5bc839fcc6faf87b166f65c3c39a2026a277fbbf75fde87, all CRCs pass. regional.csv 421 rows/88 columns; support.csv 501 rows. Retain all supported TDWG3 recipients and both existing all-support weights; CA 51 regions/40493 of 40577 observations (3 TDWG1 groups), CV76/43945 of 44077 (6 groups). Native standardized axes are unchanged. Equal total regional weight primary; within each TDWG3 use existing cell-observer empirical weights. Equal-region/record within-region sensitivity and record-count pooled record-weight sensitivity. These define a mixture of supported recipient region distributions, not exact replay of globally cell-weighted distributions; cells may straddle TDWG3 boundaries. No use of recipient rarity, donor matching or RFF model.

For every module j:
within_j=sum_r w_r SD_rj^2
between_j=sum_r w_r (mean_rj - sum_q w_q mean_qj)^2
total_j=within_j+between_j.
Joint variance is the sum of the three marginal variances (trace of covariance). SDs and means read from actual completed regional.csv. The within/total fraction is not TPD overlap, genetic diversity or an estimate of within-population variance. All fractions conditional on the included broad botanical regions, sampling and weights.

## Results: equal TDWG3 region weight, cell-observer within each region
| Species | Module | within/total | total/native pooled variance | within/native pooled variance |
|---|---|---:|---:|---:|
| CA | joint | .9666771641 | .8134646907 | .7863577403 |
| CA | chroma | .9663347274 | .7802309404 | .7539642532 |
| CA | angle | .9620753367 | .8162523921 | .7852962950 |
| CA | outline | .9718964283 | .8442917491 | .8205641354 |
| CV | joint | .9657963019 |1.0310756478|.9958090476|
| CV | chroma | .9472361780 |1.0756040131|1.0188510344|
| CV | angle | .9741106296 |1.0138581780|.9876100281|
| CV | outline | .9755654815 |1.0076254924|.9830046487|

## Sensitivities
Equal TDWG3 weight, record within-region: joint within/total CA .9847924393 and CV .9822343912; total/native .8175465736/ .9919186271; within/native pooled .8051136845/.9742965888.
Record-count pooled region weights and record within-region: joint within/total .9955619215/.9888750355, total/native .8893529766/1.0151146544; within/native pooled .8854059583/1.0038215399. Minimum module within fraction under either record weighting >.96. Native denominator is whole-native total variance, not matched native region within variance, so these ratios are not an isolated-population comparison or estimate of loss caused by introduction. 11/51 CA and21/76 CV regions <=100 observations, no confidence intervals, no claim of module-specific statistically significant differences.

## Interpretation and boundaries
Broad recipient-region mean differences account for only ~3.3-3.4% of total head-trait trace in equal-region primary. Within-region variation predominates for every module and under both weighting sensitivities. Across these measured broad regions, whole-range phenotypic diversity is not mainly a consequence of differences in regional trait means. CA total variation below contemporary whole native reference across all three weight schemes; CV total near the reference; neither result establishes genetic founder effects. Within broad TDWG3 can include substantial local geographic/phenotypic heterogeneity and repeated observations of individuals. This does not exclude narrower isolated populations, different regional dependence or TPD shape, or region-specific selective/founder processes. Part I within-taxon fraction .705 is a different grouping/reference/cohort and cannot be directly compared numerically. No new P values, model fitting, significance search, main or manuscript edits. Proceed with already fixed companion for 1-degree within/between variance and fifth-other-occupied-cell isolation; exact group/count merge and seven subset TPD allocation pending.
