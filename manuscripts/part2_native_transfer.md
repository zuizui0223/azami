# How well do native floral phenotypes predict occupied climates after introduction?

## Part II | Transfer test

A species can occupy a wider range of climates after introduction even if the association between floral phenotype and climate persists. To separate these questions, we asked whether native-range associations improved the probability assigned to the observed climate of a flower after accounting for the distribution of climates recorded for the species in the target range.

## Results

We evaluated 161,089 observations without geographic aggregation or floral categories. At the original bandwidth of 0.5 native standard deviations, conditioning on continuous floral traits reduced the geometric mean probability assigned to the observed climate relative to the species-only benchmark. The reduction was 0.62% in native *Cirsium vulgare* and 0.71% in native *C. arvense* with held-out observers. It was larger in the introduced ranges (4.78% and 3.50%, respectively). Restricting evaluation to introduced records with effective native support of at least 20 in both domains gave reductions of 5.94% and 3.89%. Poor performance at this bandwidth extended to the native benchmark.

At a broader bandwidth of one native standard deviation, floral information improved prediction within the native ranges of both species. The improvement was 0.49% in each species with record weights. In the introduced range, full-strength predictions yielded a change of −0.237% in *C. vulgare* and +0.003% in *C. arvense*. Neither species showed a consistent gain from transferring the native prediction at full strength. The native and introduced evaluations differ in training size and target climate distributions. We did not test their difference as a paired contrast.

A fixed mixture assigning 10% weight to the broader conditional prediction and 90% to the species-only baseline gave a small gain in both introduced ranges. The gain persisted among observers who had no native records for that species and under equal observer weighting. The mixture was a sensitivity analysis. The 10% weight is neither an estimate of the fraction of conserved niche space nor an optimized mixing coefficient.

| Species | Setting at bandwidth 1 | Native (%) | Introduced (%) | Conditional 95% interval, introduced (%) |
|---|---|---:|---:|---:|
| C. vulgare | Record, full | +0.494 | −0.237 | −0.355 to −0.119 |
| C. arvense | Record, full | +0.490 | +0.003 | −0.090 to +0.095 |
| C. vulgare | Record, 10% | +0.0680 | +0.0160 | +0.0043 to +0.0276 |
| C. arvense | Record, 10% | +0.0681 | +0.0158 | +0.0065 to +0.0250 |

## Interpretation

For *C. vulgare*, the previously documented broadening across shared phenotypes raises a question about how those phenotypes are redistributed within the wider climate pool. Here a weakly weighted native prediction retained some information about that redistribution. The small magnitude and bandwidth sensitivity limit any claim of niche conservatism. Calibration, measurement error, seasonal sampling and changes in the geographic composition of observations remain alternatives to biological changes in climate associations. These results cannot identify genetic adaptation, plasticity or the loss of a physiological constraint.

## Methods

We treated the native range as a training sample and the introduced range as a test of whether native associations between floral appearance and climate generalize. Our baseline used the empirical distribution of climates occupied by the focal species in the test range. Thus, both predictors knew the same set of observed climates and their relative frequencies. The conditional predictor additionally used the query flower's phenotype. This is a test of assigning observed climates to observed phenotypes, not a prediction of the geographic range, unoccupied habitat or physiological tolerances.

We retained 161,089 observations with three complete photographic traits and five annual climate variables, without geographic binning, spatial thinning or discretizing traits. The traits were corolla chroma, image-referenced capitulum angle and projected outline aspect ratio. WorldClim 2.1 monthly normals at 10 arc minutes supplied mean annual temperature, temperature seasonality, annual precipitation, precipitation seasonality (100 times monthly standard deviation divided by monthly mean plus one), and mean solar radiation. We standardized each dimension using only native training records for that species and split. The primary analysis used equal record weights and Gaussian bandwidth 0.5 in native standard deviations. We repeated it with bandwidth 1 and with equal total weight per observer within each sample.

Let t denote a query phenotype and e_j a candidate climate from the target range. Let a_i be the normalized native training weight and b_j the target weight. The Gaussian kernel is K(x,y) = exp(−||x−y||²/(2h²)). We calculated

    L_i(e_j) = a_i K(e_j,e_i) / sum_k a_k K(e_j,e_k)
    S(t,e_j) = sum_i L_i(e_j) K(t,t_i)
    q(j|t) = b_j S(t,e_j) / sum_l b_l S(t,e_l).

Under kernel smoothing this reweights the target baseline by the native conditional-to-marginal climate density ratio. The native phenotype marginal cancels in normalization. Equal climates receive identical multipliers. For speed, we first computed the weighted mean of L over all candidates. The resulting denominator is algebraically identical to explicitly constructing the full candidate matrix. A synthetic test verifies that identity.

We used native kernel effective sample size (inverse sum of squared normalized weights) to flag limited support. Where climate effective size fell below 20 we replaced L with the native training weights before target normalization. For a phenotype with effective size below 20 we assigned the baseline directly. We report all records and a sensitivity restricted to queries passing both criteria. The latter retains the same candidate set. A further sensitivity mixes 10% conditional prediction and 90% baseline without fitting a mixing weight.

The score is the weighted mean log probability ratio for the climate paired with each phenotype, log[q(j|t_j)/b_j], in nats per observation. Positive values favor native transfer. The percentage change in geometric mean assigned probability is 100[exp(score)−1]. For the native benchmark, observers were randomly assigned to two disjoint folds within species and each fold was predicted using the other. We also evaluated introduced records from observers absent in the native data. The benchmark tests observer transfer rather than geographic extrapolation. It trains on fewer records than the full native fit.

The reported 95% intervals use a normal approximation with clustered score contributions by target observer. They condition on fitted native kernels and target climate distributions. They omit model-fitting uncertainty, spatial dependence across observers and uncertainty in the observed climate pool. All analyses use contemporary records, not longitudinal records of colonization. The target pool characterizes realized sampling opportunities and is distinct from a background of environmentally accessible land.

## Reproducibility

[Run 49918306031](https://github.com/zuizui0223/azami/actions/runs/49918306031) at commit 78830f364ba736b24553fa9c96be033ced702a90. Artifact 17055836652, SHA256 e75ad7096bacf8c618a8fa92d358ce6b3336d78eec7585a9d8277ec527f1dc16. Run python test.py, python verify.py and python plot.py using NumPy, SciPy, pandas and Matplotlib. The original run uses protected repository sources. The 80 output rows include overlapping sensitivity analyses. The figure plots the percentage change in geometric mean assigned probability, not a classification accuracy. The two rows of panels have different scales. The logged scores in transfer.csv are in nats, including both mixture weights.

[Continuous phenotype geometry](https://github.com/zuizui0223/azami/blob/08910ed14e32c40f37509c5f7783ece1873dd6ef/manuscripts/part2_continuous_climates.md) uses a different primary climate product and describes breadth. This transfer test uses WorldClim and measures incremental prediction.
