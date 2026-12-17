# Continuous gradients in the predictive value of floral phenotype

## Results

The two species showed no consistent mean penalty for introduced status. After continuous adjustment, the introduced versus native contrast in C. vulgare changed from −1.98% [−5.68, 1.87] in B to +2.90% [0.73, 5.12] in W. The latter estimate fell to +1.72% with an interval spanning zero under observer balancing. C. arvense showed +0.56% [−1.29, 2.45] and +1.04% [−1.63, 3.79], respectively. Brackets indicate approximate conditional spatial 95% intervals at 500 km.

Exploratory differences in gradients were more pronounced in B. Values below quantify relative changes in geometric mean predictive gain for a doubling of the indicated variable at a fixed value of the other covariate. The contrast is computed on the log scale before conversion to percentages.

| Species | Split | Variable | Native | Introduced | Introduced vs native gradient |
|---|---|---|---:|---:|---:|
| C. vulgare | B | 1 + climate novelty | +0.56% | −6.82% [−11.08, −2.36] | −7.34% [−13.94, −0.23] |
| C. vulgare | W | 1 + climate novelty | +1.21% | −3.49% [−7.47, 0.65] | −4.65% [−11.02, 2.18] |
| C. arvense | B | geographic distance | −0.20% | −3.33% [−5.09, −1.54] | −3.14% [−5.22, −1.01] |
| C. arvense | W | geographic distance | +2.76% | −0.88% [−3.50, 1.81] | −3.54% [−7.21, 0.28] |

Both gradients were examined in both species. The table highlights patterns selected after inspection. Complete results are in smooth_scores.csv. The B contrasts persisted with observer balancing (−9.41% and −2.83%, respectively) and at 1,000 km spatial dependence. In C. arvense B, the largest native observer weight fell from 24.2% to 1.25% and effective native observer count increased from 14 to 114. In W, the observer-balanced distance contrast for C. arvense was −3.44% [−6.20, −0.60], although the introduced slope alone remained uncertain.

The conclusions depend on the target population. Giving all eligible introduced observations equal weight in B yielded +1.11% for the C. vulgare novelty gradient and +0.66% for the C. arvense distance gradient, both uncertain. Thus the negative gradients describe the weighted overlap population only. Neither is a demonstrated species-specific mechanism. No formal between-species contrast was tested.

## Support diagnostics

Split A had disjoint geographic distance ranges in C. vulgare. In C. arvense A the apparent +6.67% [2.19, 11.34] mean contrast came from only 26.7 effective introduced records and residual imbalance (maximum absolute standardized difference 0.217). A is retained for audit in both CSV files and omitted from figure estimates after diagnostic review. In B and W the corresponding maximum differences were below 0.06. Introduced effective record counts in B and W were 137 and 463 for C. vulgare and 1,689 and 2,637 for C. arvense, despite evaluating all 44,077 and 40,577 introduced records per design. This limits generalization to the full introduced range.

## Methods

This exploratory reanalysis replaces the earlier pairwise distance and climate novelty tolerances with continuous adjustment. We retained the previously defined 12,000-record native training samples per species and split. A and B withhold opposite geographic extremes of the native range and W concentrates training in western Europe. The original geographic holdout design, including a 200 km separation of distant native tests from training, is unchanged. We use all eligible distant native test records and every introduced record in each design. No geographic aggregation or phenotype categories are used.

For each flower we used the same native-trained model of continuous chroma, image-referenced orientation and outline to predict occupied climate. Each test range supplied half the candidate climate probability mass, with equal record weights within range. This reference distribution remained fixed across weighting analyses. The outcome g is the log ratio of probability assigned to the actual climate using phenotype to the reference probability. This assesses predictive information given a known test climate distribution. Previous matched analyses changed the candidate pool with the matching rule, so differences between analyses can reflect both adjustments and reference distributions.

The covariates are log2(d) for great-circle distance in km to the nearest training record and log2(1+c) for Euclidean distance c to the closest training climate in five standardized climate variables. We fit a logistic model of introduced status with cubic B-splines (five quantile knots per covariate), tensor products, and both linear terms. We standardized basis columns and added 0.05 times the squared coefficient norm to the negative log likelihood. This is a descriptive balancing model. We weighted native records by fitted introduced probability and introduced records by its complement, normalizing separately within ranges. A three-knot model tests smoothness sensitivity. In a separate analysis we used equal observer mass within each range before fitting and weighting. This changes evaluation weights only. All models use the same raw predictions. Unweighted estimates give each record equal mass within its range.

We report 100 × expm1 of the between-range difference in weighted mean g. Negative contrasts indicate smaller predictive gains in introduced records. We also regressed g separately in each range on both log covariates simultaneously. These gradients are linear summaries on the transformed scales. Only the balancing step is nonlinear. The distance coefficient describes a doubling of d at constant novelty. The novelty coefficient describes a doubling of 1+c at constant distance, for example from c=1 to c=3. The introduced minus native slope compares the proportional changes. The observational design does not establish causal effects.

We report spatial sandwich intervals conditional on the fitted weights, predictions, training samples and candidate pool, using compact Wendland kernels at 500 and 1,000 km. Additional standard errors cluster by observer. No multiplicity correction was applied. The inverse sum of squared normalized weights summarizes effective record counts and, after summing weights by observer, effective observer counts. These measure concentration and do not ensure geographic replication. The maximum absolute standardized mean difference checks raw and transformed covariate means. It does not guarantee joint overlap. Where native and introduced distance ranges are disjoint, fitted estimates are retained for audit only and excluded from cross-range interpretation.

## Reproduction

[GitHub Actions run](https://github.com/zuizui0223/azami/actions/runs/49949703931) used protected source observations. Aggregate exports are included in smooth_raw. Run python summarize_smooth.py and python plot_smooth.py with NumPy, pandas, SciPy, scikit-learn and Matplotlib. Run python test_smooth.py for simulated controls. The earlier comparison table is from the [tolerance-based analysis](https://github.com/zuizui0223/azami/blob/bb7d5fdb3d92cc3bbcee86d8e23a5ca89d939628/manuscripts/part2_overlap_transfer.md).
