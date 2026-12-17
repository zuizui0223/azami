# Geographic and climatic overlap in cross-range prediction

## Results

Using all compatible records gave no consistent evidence of an additional prediction loss in introduced populations. When the distance tolerance was 100 km and the difference in climate novelty was at most 0.2, four contrasts were positive and one was negative. All five approximate spatial intervals included zero at both 500 and 1,000 km. The sign varied between training regions in C. vulgare. In C. arvense W, phenotype-based prediction reduced the geometric mean probability relative to the climate-only benchmark in both ranges (native −2.35%, introduced −1.32%). A positive contrast need not mean an absolute gain.

| Species | Design | Previous introduced records | Weighted native / introduced records | Effective records N / I | Introduced vs native (%) [95% spatial interval] |
|---|---|---:|---:|---:|---:|
| C. vulgare | A | 0 | 0 / 0 | — | No overlap |
| C. vulgare | B | 59 | 560 / 165 | 116 / 84 | −1.96 [−6.54, 2.83] |
| C. vulgare | W | 253 | 485 / 1,045 | 332 / 358 | +1.53 [−1.19, 4.32] |
| C. arvense | A | 22 | 974 / 22 | 277 / 22 | +1.54 [−3.59, 6.93] |
| C. arvense | B | 307 | 2,268 / 6,700 | 348 / 746 | +0.76 [−1.32, 2.88] |
| C. arvense | W | 388 | 5,169 / 1,290 | 488 / 588 | +1.05 [−2.80, 5.06] |

The table uses 500 km spatial intervals. The previous column reports one-to-one matching with the same tolerances. In C. arvense B, the largest native observer supplied 25.7% of weight and the effective number of native observers was only 12.6. Increased record counts therefore overstate the gain in independent information.

Geographic matching alone retained 38,773 of 40,577 introduced C. arvense records in W (95.6%), with a +0.62% contrast [−0.70, 1.97]. The equivalent C. vulgare comparison included 10,111 of 44,077 records (22.9%) and gave +3.47% [1.52, 5.46]. Requiring comparable climate novelty reduced coverage to 3.18% and 2.37% in W respectively. The largest coverage under both criteria was 16.51% for C. arvense B and 2.37% for C. vulgare W. At 25 and 250 km tolerances, no dual comparison had a 500 km interval entirely below zero. One positive contrast at 250 km in C. vulgare W narrowly excluded zero (+2.00% [0.02, 4.02], exploratory, no multiplicity correction).

## Implications for Part II

Native floral information had limited predictive value across the full introduced distributions. Within the geographic and climatic overlap of the two ranges, the analysis did not detect a consistent additional penalty associated with introduced status. Neither equivalence nor a complete explanation by geography is established. The full-range analysis and the weighted comparison address different populations and use different baseline distributions.

## Methods and estimand

This is a retrospective sensitivity analysis of the two Cirsium species. We retained the [native training samples and test definitions](https://github.com/zuizui0223/azami/blob/bd2d7a0e18425fa60a27f87151ff7531aab1ffd1/manuscripts/part2_distance_overlap.md) from the one-to-one analysis. A and B hold out opposite geographic extremes. W concentrates the 12,000 native training records in western Europe. Observers in each test are excluded from training. We use continuous floral traits and five climate variables with no geographic aggregation. The test is conditional on the climate distribution observed in the comparison sample.

For every test record, d is the nearest geographic distance to a training record in km. Novelty c is the Euclidean distance to the nearest training climate after standardizing all five variables by their native training means and standard deviations. These two nearest observations may differ. Each native and introduced test record can participate in every cross-range link satisfying |Δd| ≤ 100 km and |Δc| ≤ 0.2. We repeat the comparison with 25 and 250 km distance limits and with the 100 km limit alone. Matching novelty controls the magnitude of climatic departure, not the specific climate or the axis of departure.

We constructed a local weighting scheme for this analysis. If native record j has k_j compatible introduced records and introduced record l has k_l compatible native records, the link receives mass proportional to 1/(k_j + k_l). We normalize link masses to sum to one. Each record receives the sum of masses incident on it. This gives equal total mass to either range and positive weight to every record with a compatible partner. No observation is counted as an independent replicate for every link. In a completely connected group with N native and I introduced records, the group mass before normalization is NI/(N+I). We report inverse squared-weight sums at record and observer levels within range. These describe weight concentration and do not measure spatial independence. Fewer than 20 supported records on either side triggers reporting of counts only.

We predict occupied climate from chroma, capitulum orientation and outline with the existing Gaussian kernel predictor at bandwidth one training SD. Training records have equal weight. Candidate climates pool both ranges with equal total mass and the within-range weights above. Sensitivity analyses use a uniform candidate pool over supported records or mix 10% of the conditional probability with 90% of the baseline. Evaluation weights are unchanged. The score g is log(conditional probability / climate-only baseline probability) for the observed climate. We compute the weighted mean for each range and report 100 × [exp(mean g introduced − mean g native) − 1]. A negative contrast means lower predictive gain in introduced records.

Approximate conditional 95% intervals use the previous compact spatial covariance kernel at 500 and 1,000 km. A separate observer-clustered uncertainty estimate is also supplied. All estimates condition on training records, links, weights and the candidate pool. The same observations contribute to multiple designs. Sparse support, limited independent geographic replication, and changes to the candidate pool constrain interpretation. Comparisons address a residual range association in overlapping records only. They cannot identify a causal effect of introduction or quantify the fraction of the original loss caused by distance.

## Reproduction

[GitHub Actions](https://github.com/zuizui0223/azami/actions/runs/49945759155) used protected inputs and exported aggregate tables only. In the extracted archive, run python summarize_overlap.py followed by python plot_overlap.py with NumPy, pandas, SciPy and Matplotlib. The matched comparison table comes from the previous analysis. Compile the prediction kernel with g++ -O3 -shared -fPIC -fno-math-errno geo_kernel.cpp -o geo_fast.so and run python test_overlap.py to check identical populations, zero overlap and brute-force weight calculations.
