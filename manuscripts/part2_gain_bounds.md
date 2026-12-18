# Limits on predictive gain from native floral information

## Results for Part II

We asked whether weakening the influence of native floral associations could improve prediction within the introduced range. Across 84,654 introduced records, the largest observed improvement in the geometric mean probability of the occupied climate was 0.0333% for C. vulgare and 0.0189% for C. arvense. Allowing any constant mixture weight between 0 and 1, including untested intermediate values, bounded the gains in these samples below 0.034% and 0.019%, respectively. The largest gains used 30% phenotype weight for C. vulgare in split A with equal observer weights and 20% for C. arvense in split B with equal record weights. These choices use evaluation outcomes and do not estimate prospective performance.

Spatial dependence limited the precision of these bounds beyond the observed samples. At 500 km, approximate one-sided 95% limits simultaneous across all eight settings and all constant mixture weights reached 0.394% for C. vulgare and 1.013% for C. arvense. The small gains on the evaluated records support a narrow conclusion. For this fitted predictor and climate reference, native floral associations added little information for distinguishing occupied climates within the observed introduced sample.

## Sensitivity

| Spatial cutoff | Largest simultaneous upper limit across eight settings at that cutoff |
|---|---:|
| 250 km | 0.700% |
| 500 km | 1.013% |
| 1,000 km | 1.467% |
| 2,000 km | 1.884% |

Accounting simultaneously for all four cutoffs, the largest upper limit was 2.127% (rounded upward). Each cutoff represents a different assumption about covariance. These are upper limits, not estimated gains. The largest absolute improvement over the baseline observed among tested constant weights was much smaller. The earlier finding of no consistent significant loss under spatial adjustment remains unchanged.

## What the limits describe

The starting question is how much native floral information can improve the probability assigned to the actual occupied climate of an introduced flower, given the species' observed distribution of introduced climates. The design follows the [spatial uncertainty analysis](https://github.com/zuizui0223/azami/blob/3a893e8ce0112cf169b1e12996f014e31e2e316d/manuscripts/part2_spatial_uncertainty.md). In each species, splits A and B withhold opposite native geographic extremes before training on 12,000 native records. We evaluate every introduced observation (44,077 C. vulgare and 40,577 C. arvense). Splits reuse the introduced sample. Chroma, orientation and outline are continuous and no geographic grid aggregation is performed.

Let h be the conditional probability assigned to the observed climate divided by its probability under the phenotype-free baseline. For a constant mixture weight a between zero and one, the weighted mean log gain is f(a) = mean log[1 + a(h − 1)]. The reported gain is 100 × expm1[f(a)]. The baseline is recovered at zero. This percentage describes the relative change in geometric mean probability. The full conditional prediction has a = 1. The same value of a applies to every observation in a given evaluation. We used the existing kernel with bandwidth one native training SD and both equal-record and equal-observer weighting.

### A deterministic limit for these observations

We scored 13 positive weights and included zero by definition. The largest observed score is an optimistic benchmark because it uses outcomes from the evaluation range. Concavity of the log of an affine positive function puts f below each tangent. At each of the 12 interior weights b we calculated the mean of the left and right endpoint contributions of the tangent. For q = 1 + b(h − 1) these are log(q) − b(h − 1)/q and log(q) + (1 − b)(h − 1)/q. Each tangent is the linear interpolation of its endpoints. The maximum of the lower envelope of these tangents, evaluated at endpoints and all interior line crossings, bounds the largest possible gain over the entire interval. The numerical test checks the envelope against direct evaluation at 3,001 weights in 60 simulations.

### Spatial uncertainty

We calculated spatial sandwich errors of the 24 endpoint means per setting, with the previous compact Wendland covariance kernel applied to chord distance at 250, 500, 1,000 and 2,000 km. For each endpoint we added a one-sided normal critical value times its standard error. If all endpoint upper limits hold, every interpolated line remains an upper bound on the corresponding expected score. Maximizing the lower envelope then provides an approximate simultaneous upper confidence limit for all constant weights, even if chosen after inspecting performance. The Bonferroni divisor was 24 for one setting, 192 for all eight settings at one cutoff, and 768 for all settings and four spatial cutoffs. The observer-only estimates are a separate diagnostic. The spatial analyses do not assume independent splits. The normal approximation and the spatial covariance estimates are conditional on the training samples, test climate pools, weighting and fitted predictor. A cutoff is a sensitivity setting, not an estimated correlation length.

The bounds do not cover refitting the kernel, varying the mixture by observation, other traits, different climate pools or different prediction methods. There was no prespecified ecological equivalence threshold. Failure to improve consistently does not establish absence of an association or an effect of invasion.

## Reproduction

The [four jobs](https://github.com/zuizui0223/azami/actions/runs/50251881653) used protected records. Run python summarize_bounds.py then python plot_bounds.py from the archive with pandas, SciPy, NumPy and Matplotlib. The included aggregate tables and the reference file hac_scores.csv suffice. In limits.csv, sample_bound is the deterministic limit, setting is the conditional 95% upper limit within one setting, joint covers the eight settings at one radius and radii additionally accounts for the four spatial radii. The observer row is excluded from the four-radius family.
