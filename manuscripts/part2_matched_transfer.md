# How much does floral phenotype add to climate prediction across ranges?

## Results

Native floral relationships provided limited additional information about the climates occupied by introduced plants. Using 12,000 native training observations per species and split, the conditional model improved point predictions for randomly withheld native observers in all eight combinations of species, split and weighting. Gains were uncertain in several combinations. At geographically distant native sites, seven of eight observer-clustered intervals included zero. In the introduced range, the geometric mean probability assigned to the observed climate fell by 0.157–0.696% relative to the species-only baseline. All eight conditional intervals lay below zero. These settings share observations and do not constitute independent replications.

### Change in geometric mean probability relative to the species-only baseline (%)

Record weights, bandwidth 1, full conditional prediction. Brackets give conditional 95% intervals. A and B correspond to folds 0 and 1.

| Species | Split | Random native | Distant native | Introduced |
|---|---|---:|---:|---:|
| *C. vulgare* | A | +1.102 [0.699, 1.507] | −0.357 [−0.622, −0.093] | −0.295 [−0.465, −0.124] |
| *C. vulgare* | B | +0.372 [0.129, 0.615] | +0.060 [−0.120, 0.240] | −0.696 [−0.833, −0.558] |
| *C. arvense* | A | +0.125 [−0.373, 0.626] | +0.048 [−0.071, 0.167] | −0.303 [−0.423, −0.182] |
| *C. arvense* | B | +0.495 [0.134, 0.856] | +0.052 [−0.103, 0.207] | −0.329 [−0.469, −0.188] |

The introduced tests included 44,077 observations of *C. vulgare* and 40,577 of *C. arvense*. Distant native tests included 6,112 and 9,175 observations respectively per split. The random native tests included 2,175 and 2,388 observations for *C. vulgare* and 2,993 and 3,372 for *C. arvense*.

### Training size and sensitivity

At bandwidth 1, introduced scores for full conditional prediction remained negative at each of the five training sizes from 1,000 to 12,000. Losses ranged from 0.660 to 1.258% at 1,000. Restricting queries to those with native support at 12,000 retained losses of 0.162–0.691%. At bandwidth 0.5, introduced losses reached 4.235–8.656% and even random native gains were inconsistent, indicating substantial sensitivity to smoothing.

In the broader native pool, full conditional predictions at 20,000 still yielded changes of −0.397 to −0.046% across all introduced observations, with six of eight intervals below zero. Giving the conditional prediction only 10% weight produced small gains of 0.007–0.043% in this comparison, with six intervals above zero. The same mixture at 12,000 in the geographically restricted design yielded −0.012 to +0.019%. The mixture is a sensitivity analysis. Its weight was not independently optimized.

## Interpretation

A small transferable signal may coexist with poor performance when native associations receive full weight. The contrast among destinations persists when the training observations are identical. Increasing sample size reduced some losses, and these curves do not establish a performance ceiling. Median distances to the nearest training location ranged from 3.4 to 5.8 km for random native observations, 392 to 993 km for distant native observations and 5,271 to 6,319 km for introduced observations. Weak performance within distant parts of the native range leaves geographic separation as a plausible contributor. The results cannot isolate an effect of invasion or establish that phenotype–climate associations disappeared. They address a different prediction task from the among-taxon associations in Part I.

## Methods

We tested whether native floral information improves prediction of which climate a flower occupies in the introduced range. The empirical baseline used the full distribution of climates observed for that species in each test sample. The conditional model reweighted the same candidate climates using a relationship learned entirely from the native training sample. This assesses relative prediction within a known set of occupied climates. It does not forecast the geographic extent of an invasion.

All 161,089 complete observations formed the source cohort. We used continuous corolla chroma, image-referenced capitulum angle and outline aspect ratio, together with five annual WorldClim variables (temperature mean and seasonality, precipitation total and seasonality, and solar radiation). Variables were standardized using the respective training data. There was no geographic binning, trait classification or reduction to one record per pixel.

### Three destinations at matched training size

We projected native locations represented as unit vectors on the sphere onto their first principal axis. For each species we alternately held out the lowest and highest fifth of the ordered locations (A and B). This replaces the earlier median split to leave enough observations for a third validation sample. We excluded from the remainder all observers present in the distant native or introduced samples. A random tenth of the remaining observers supplied the within-region native test. Training observations were restricted to other observers and locations more than 200 km from every distant native and introduced record. For each direction, the same 12,000 native observations trained all three predictions. We evaluated every introduced record in both directions. Each observer was absent from training for the associated test. Random native observers could be close to training sites. The two geographic directions are sensitivity checks and reuse introduced records.

We permuted the eligible training pool once per direction with fixed seeds and used nested prefixes of 1,000, 3,000, 5,000, 10,000 and 12,000 observations. We also drew nested samples of 12,000 and 20,000 from the full native region excluding observers in the random and introduced tests. This second comparison uses the same two test samples and allows a wider geographic training pool. It has no distant-native test. It is a separate learning curve. Each size and direction used one draw. Differences across sizes can reflect the composition of that draw.

### Prediction and interpretation

We retained the [native climate prediction model](https://github.com/zuizui0223/azami/blob/2511db7bf80579d1c44515d25c723226268d132e/manuscripts/part2_native_transfer.md). Gaussian kernels in continuous trait and climate space estimate similarity between the query flower and native training observations around each candidate climate. This similarity reweights the species-only climate probabilities. We normalized over all candidate observations in the test sample. Low effective native support (below 20) triggers the original fallback. In the supported sensitivity analysis the test queries must pass both support checks, with the original candidate pool retained.

The primary comparison uses bandwidth 1 native SD because it performed well in the earlier native observer split. We include the original 0.5 setting, equal observer weights, and a 10% conditional plus 90% baseline mixture. These comparisons are exploratory. The score is the weighted mean log probability ratio assigned to observed climates. Percentage change is 100 × [exp(score) − 1]. The conditional 95% intervals cluster contributions by test observer. They omit uncertainty from training-sample choice, shared target climate pools and spatial dependence among observers. These intervals are for individual scores. Comparisons among destinations are descriptive. Distance and climate availability differ across destinations. An adverse score is evidence about this predictor, not a direct measurement of biological niche change.

## Reproducibility

[Four successful jobs](https://github.com/zuizui0223/azami/actions/runs/49931795505) at [d54665f](https://github.com/zuizui0223/azami/tree/d54665f75e9e3a2200cbcfec18267e306eacf7f3) generated the aggregate outputs. Recomputing predictions requires the repository and protected source data. To rebuild the summary and figure from the packaged aggregates, run `python validate_matched.py` and `python figure.py` from the extracted directory with NumPy, pandas, SciPy and Matplotlib available. To check the kernel on synthetic data, run `g++ -O3 -shared -fPIC -fno-math-errno geo_kernel.cpp -o geo_fast.so` followed by `python test_matched.py`.
