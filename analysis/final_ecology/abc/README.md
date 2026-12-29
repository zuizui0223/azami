# R2 sensitivity to climate support and slope pooling

[Actions run](https://github.com/zuizui0223/azami/actions/runs/52454445341) · [Driver](../r2_abc.py) · [All 90 estimates](results.csv)

Exploratory comparison on reused observations. The three previously discussed associations were known before these analyses. Mean temperature and chroma were flagged after an earlier paired measurement replay and remain part of the twelve other associations. No specification is selected according to its p-values.

Both complete panels use the archived angle. Main uses the geometrically corrected legacy outline and original chroma. GrabCut updates outline and chroma together. Their eligibility sets and standardization differ, so cross-panel differences can reflect sample composition. [Paired replay](../paired_main/paired.csv) isolates substitution at fixed support under the historical estimator.

Each panel uses 1° medians, historical equal-taxon scaling and five simultaneous climate predictors. There is no repeated cell subsampling. Each trait's full-panel covariance is fitted once using the historical section and taxon random effects and taxon-specific spatial model. Within-taxon centering removes intercepts. The projected covariance includes spatial and residual variance, taxon slopes and shared slopes for known sections. Unmapped taxa have no shared section effect. Normal intervals condition on fitted covariance and weights. Holm adjustment covers all 15 slopes per panel and method, not the full series of exploratory comparisons.

- A retains cells with at least one analogue from another taxon in another geographic sector inside the historical five-axis radius. Taxa with fewer than two retained cells do not contribute slopes. Within retained taxa, cell weights are uniform.
- B fits five simultaneous within-taxon slopes per taxon and pools each coefficient by inverse marginal variance including slope heterogeneity. It excludes numerically singular designs (condition number ≥ 10⁶). The final covariance propagates dependence between taxa in the same section.
- C averages Gaussian similarity to the nearest cell of each other-sector taxon. The bandwidth is the historical radius. A and C normalize weights to equal total mass per contributing taxon before fitting a common slope. B and C use the full available climate gradients.

## Results

All six covariance fits converged. Main had 153,527 observations and 7,112 cells with 10 of 63 taxa unmapped. GrabCut had 154,462 observations and 7,139 cells with 11 of 63 unmapped. A retained 6,425 and 6,450 cells respectively. All methods retained 63 taxa per panel. One covariance parameter reached a bound for main chroma and both outline fits.

Standardized slopes with two-sided unadjusted p in parentheses. Other hits exclude the four displayed slopes.

| Panel | Method | Rain → angle | Radiation → angle | Precipitation seasonality → chroma | Mean temperature → chroma | Other p < .05 |
|---|---|---:|---:|---:|---:|---|
| main | A | -0.0166 (0.787) | -0.0949 (0.135) | 0.1748 (0.000259) | -0.0108 (0.875) | outline annual_rain -0.1688 (0.00502) |
| main | B | 0.0154 (0.651) | -0.0274 (0.506) | 0.0980 (0.0181) | -0.0442 (0.343) | None |
| main | C | 0.0090 (0.844) | -0.0782 (0.191) | 0.1405 (0.00342) | 0.0048 (0.932) | None |
| grabcut | A | 0.0296 (0.627) | -0.0711 (0.258) | 0.1558 (0.00106) | -0.0224 (0.732) | chroma annual_rain 0.1415 (0.0164) |
| grabcut | B | 0.0131 (0.684) | 0.0049 (0.897) | 0.0784 (0.0563) | -0.0885 (0.0514) | None |
| grabcut | C | 0.0316 (0.479) | -0.0183 (0.753) | 0.1268 (0.00839) | -0.0378 (0.488) | None |

Only A retained the positive precipitation seasonality–chroma slope after Holm adjustment in both panels. Neither angle association reached nominal significance in any of the six analyses. No additional association survived correction. These all-cell summaries address different population contrasts from the original rarefied pair estimator. They cannot isolate the effect of any one design change.
