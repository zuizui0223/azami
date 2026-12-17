# Cross-species tests of continuous prediction gradients

## Results for Part II

Within the geographic and climatic overlap of native and introduced observations, we found no consistent evidence that the two species differed in their prediction gradients. None of the eight primary species contrasts survived Holm adjustment at the 5% level. The strongest was the introduced distance slope in design B. Predictive gain changed by +2.18% per doubling of distance in C. vulgare and −3.33% in C. arvense. The species contrast was +5.70% (nominal spatial 95% interval +1.13 to +10.47%, unadjusted p = 0.0139, adjusted p = 0.111). In W it was +0.42%. The result remained unresolved with 1,000 km spatial covariance and observer-balanced overlap weighting.

| Design | Variable | Introduced slope contrast CV vs CA | Holm p | Species contrast in slope change across ranges | Holm p |
|---|---|---:|---:|---:|---:|
| B | Distance | +5.70% | 0.111 | +4.78% | 0.783 |
| W | Distance | +0.42% | 0.808 | +2.98% | 0.803 |
| B | 1 + novelty | −5.25% | 0.783 | −5.59% | 0.803 |
| W | 1 + novelty | −2.97% | 0.803 | −5.47% | 0.803 |

## Sensitivity to the population being compared

In design B, equal weighting of all test observations yielded a positive contrast for the introduced novelty slope (+3.80%, Holm p < 0.001) and a positive contrast in the change in this slope across ranges (+3.58%, Holm p = 0.0115). Both survived the broader 24-test correction (adjusted p = 0.0002 and 0.0379). These estimates reversed direction under overlap weighting. In W the equal-weight contrasts were +0.83% and +2.97%, with adjusted p = 1 and 0.269. These results do not establish a general difference in sensitivity to climatic novelty. Equal weights describe the full test distributions and overlap weights emphasize the parts comparable within each species.

## Within-species evidence and manuscript placement

The separate 16-test audit retained two introduced gradients in the primary weighting, both in B. C. vulgare predictive gain declined by 6.82% per doubling of 1 + climate novelty (adjusted p = 0.0459), and C. arvense gain declined by 3.33% per doubling of geographic distance (adjusted p = 0.0047). Neither corresponding native-to-introduced slope change survived this correction. These conditional findings belong in sensitivity results. They do not demonstrate distinct ecological mechanisms. The main inference concerns the limited additional predictive information provided by native floral associations across the full introduced distributions.

## Methods and limitations

We revisited the [continuous prediction analysis](https://github.com/zuizui0223/azami/blob/3f8610c89a22332368b9a8f93bac6ce6ed7f4b0d/manuscripts/part2_smooth_transfer.md). Each species and design used 12,000 native training records. We evaluated all 44,077 introduced C. vulgare and 40,577 introduced C. arvense records plus the corresponding held-out native observations. B holds out a geographic extreme for each species. W restricts training to western Europe. We omitted A on the basis of the previous support diagnostics. The measured floral traits and geographic coordinates remain continuous, with no geographic aggregation.

The outcome g is the log ratio of the probability assigned to the observed climate using floral phenotype versus a phenotype-free reference. Both use a test climate pool with equal mass per range. Within each species and range we regressed g simultaneously on log2 distance to the nearest training location and log2(1 + novelty). Novelty is the distance to the closest training climate in five standardized climate dimensions. The models use the previous species-specific overlap weights derived from spline logistic regressions of range status on both covariates. Observer-balanced weights and equal weights within range provide sensitivity checks. The two species can differ in the climate distributions, support and training geography underlying these gradients.

We compare CV minus CA. For each predictor, the first contrast is the difference of introduced slopes. The second subtracts the corresponding difference of native slopes. Positive values mean a more positive slope or change in CV. Estimates and intervals use 100 × expm1 of the log-scale contrast. The resulting percentages are relative differences in probability ratios per doubling, not differences in classification accuracy. A doubling of 1 + novelty includes a change from novelty 1 to 3.

We stack the signed influence contributions of both species, aggregating identical coordinates for covariance computation only. The spatial sandwich variance includes cross-species pairs with a compact Wendland kernel at 500 km and again at 1,000 km. A separate sensitivity analysis clusters by observer ID across species. The intervals condition on training data, prediction surfaces, overlap weights and candidate pools. We checked spatial calculations against dense covariance and required zero contrast variance for identical inputs with opposite signs.

The main family contains eight two-sided normal tests (two gradients × two designs × two contrast types) with Holm adjustment under the primary overlap weighting. The same correction is reported separately for each alternative weighting, as well as a combined correction over 24 tests. We also audited 16 within-species tests per weighting (two species × two designs × two gradients × introduced slope or change from native). Intervals in the figure and tables are nominal. These are exploratory comparisons selected after viewing the earlier analyses. Multiplicity correction here does not account for the full history of model exploration. The designs reuse observations and cannot establish causality or population-wide species differences.

## Reproduction

[Joint model run](https://github.com/zuizui0223/azami/actions/runs/49974532436) uses protected records and returns aggregate tables. Run python summarize_joint.py and python plot_joint.py from the archive with NumPy, SciPy, pandas and Matplotlib installed. The script verifies the component estimates against smooth_scores.csv from the earlier analysis. Compile with g++ -O3 -shared -fPIC -fno-math-errno geo_kernel.cpp joint_kernel.cpp -o geo_fast.so and run python test_joint.py for the covariance controls.
