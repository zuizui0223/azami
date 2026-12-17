# Spatial uncertainty in within-range climate prediction

## Main text

Across 44,077 introduced observations of C. vulgare and 40,577 of C. arvense, adding native floral information yielded small negative point estimates of predictive gain in both training splits. Accounting for spatial dependence increased standard errors by 2.11–6.08 times relative to observer clustering at a 500 km cutoff. Three of eight nominal 95% intervals excluded zero, compared with eight under observer clustering. No species and weighting combination showed a significant loss relative to the phenotype-free baseline across both splits after Holm correction at any spatial cutoff. Thus native floral information provided no consistent improvement in this prediction task. The data do not establish a general loss caused by introduction or equivalence to the baseline.

## Supplement

| Species | Weighting | A, gain % [95% interval] | B, gain % [95% interval] | Same-direction p before adjustment |
|---|---|---:|---:|---:|
| C. vulgare | Record | −0.295 [−0.662, 0.073] | −0.696 [−1.177, −0.212] | 0.116 |
| C. vulgare | Observer | −0.157 [−0.449, 0.137] | −0.524 [−0.977, −0.069] | 0.295 |
| C. arvense | Record | −0.303 [−0.753, 0.150] | −0.329 [−1.060, 0.408] | 0.381 |
| C. arvense | Observer | −0.340 [−0.613, −0.066] | −0.465 [−1.279, 0.356] | 0.266 |

At 500 km the 12-test Holm p-values were all 1 for the four introduced comparisons. The smallest Holm p-value across the four spatial cutoffs for an introduced gain was 0.519 (250 km). With 10% weight on the conditional model, introduced gains ranged from −0.012% to +0.019%, and all eight 500 km intervals spanned zero.

The direct contrast with randomly withheld native observers differed from the baseline test. Under record weighting, C. vulgare showed lower predictive gain in the introduced range by 1.38% [0.74, 2.02] in A and 1.06% [0.41, 1.71] in B. The eight-test Holm p-values were 0.00055, 0.01158, 0.06366 and 0.12346 at 250, 500, 1,000 and 2,000 km, respectively. The observer-weighted result at 500 km was uncertain (Holm p = 0.148). Neither species showed a consistent additional loss relative to distant native observations at any spatial cutoff. The difference from random native validation is sensitive to weighting and spatial scale.

The 48 original test means were reproduced to within 1e−15 log units. This analysis revises the uncertainty assessment of the earlier observer-only result. Separate analyses using a common candidate pool answer a different question.
## Methods

This reanalysis targets the within-range prediction task in [the previous consistency audit](https://github.com/zuizui0223/azami/blob/fd3cecc0c4445575c6290e7fab23e5f54d5fd678/manuscripts/part2_transfer_synthesis.md). Each species and split uses the same 12,000 native training records for three destinations. A and B withhold opposite geographic quintiles. The random native test holds out observers. The distant native and introduced tests are more than 200 km from training. All 44,077 introduced C. vulgare and 40,577 introduced C. arvense records are evaluated in each split. No geographic aggregation or phenotype classification is used.

The baseline uses the observed climate distribution within each destination. Continuous chroma, image-referenced angle and outline reweight the baseline through the native Gaussian kernel predictor (bandwidth one training SD). The primary score for each record is the log probability assigned to its climate relative to the baseline. We examine equal record and equal observer weighting as in the original model, plus a secondary mixture of 10% conditional prediction and 90% baseline. For a weighted mean log score or difference of means G, the reported change is 100 × expm1(G). The change measures the geometric mean probability ratio. It is not a change in classification accuracy. Native comparisons use the same fitted predictor and destination-specific candidate pools.

For each test mean we used the influence term w times (score minus weighted mean), with weights normalized within the test. For contrasts, native contributions enter with a minus sign. At each radius R, the spatial variance is the sum over all ordered record pairs of the product of the influence terms times K(r), where r is chord distance in km divided by R. K(r) = (1−r)^4(1+4r) for 0 ≤ r < 1 and zero otherwise. This accounts for covariance within and between test destinations. Duplicate coordinates are summed only for covariance computation. We used 500 km as the main spatial cutoff, consistent with previous spatial diagnostics, and 250, 1,000 and 2,000 km for sensitivity. The reference variance sums squared observer-level contributions, without the previous small-sample multiplier, which is restored for the reproduction check.

Intervals use the normal approximation ±1.96 standard errors. For a same-direction result across A and B we used the larger two-sided p-value when the signs agreed and one otherwise. This implements two one-sided intersection tests with a correction for direction. It does not assume independent splits. At each radius and mixture, Holm adjustment was applied to the original 12 comparisons (two species × two weightings × three destinations) and separately to the eight destination contrasts. The table also includes an exploratory four-test correction per destination. This is a retrospective sensitivity analysis. The uncertainty calculation conditions on training records, model choice, candidate distributions and weights. The spatial radius is a sensitivity parameter. Neither training uncertainty nor all sources of observer dependence are captured by a geographic kernel. Repeated splits reuse records. A difference from the phenotype-free baseline does not identify an effect of invasion.

## Reproduction

The [four GitHub Actions jobs](https://github.com/zuizui0223/azami/actions/runs/50015737035) export only aggregate data. The included scores.csv is the preceding matched analysis. Run python summarize_hac.py and python plot_hac.py with pandas, NumPy, SciPy and Matplotlib. Compile with g++ -O3 -shared -fPIC -fno-math-errno geo_kernel.cpp joint_kernel.cpp -o geo_fast.so and run python test_hac.py for direct matrix checks at every spatial radius.
