# Geographic transfer of floral associations with occupied climates

## Results

We tested whether the apparent loss of predictive information in introduced ranges also occurred across distant native regions. In the previous observer-only evaluation, adding continuous floral traits to the species-level climate baseline increased the geometric mean probability assigned to observed climates by 0.49% in both native species samples at a bandwidth of one native standard deviation. When training and test localities were separated by at least 200 km, the same advantage disappeared in both directions of the native split.

| Species and split | Training records | Distant native test | Introduced test | Median distance, native / introduced (km) |
|---|---:|---:|---:|---:|
| C. vulgare A | 12,785 | −0.367% [−0.552, −0.181] | −0.555% [−0.690, −0.420] | 689 / 6,320 |
| C. vulgare B | 12,049 | −0.378% [−0.575, −0.181] | −0.544% [−0.687, −0.400] | 1,658 / 6,250 |
| C. arvense A | 20,304 | −0.213% [−0.370, −0.056] | −0.740% [−0.916, −0.564] | 928 / 5,793 |
| C. arvense B | 17,671 | −0.806% [−1.128, −0.483] | −0.844% [−1.041, −0.646] | 1,744 / 5,444 |

The table uses record weights, bandwidth 1, full conditional predictions and conditional 95% intervals. Each row compares predictions from the same fitted native model. Distances are from each test observation to the nearest training locality. Negative values indicate poorer performance than the species-only climate distribution in that destination.

All eight native and all eight introduced point estimates were negative across the two species, two training directions and two weighting schemes at bandwidth 1. Conditional intervals excluded zero in seven native and all eight introduced settings. The introduced estimates were lower than the corresponding native estimates in all eight settings, but the sign of that contrast varied with bandwidth. At bandwidth 0.5, full conditional predictions also performed poorly in both destinations. The previously observed small gains from mixing 10% of the bandwidth-1 prediction into the baseline were uncertain in the geographically separated tests. All eight introduced intervals for this mixture included zero.

## Discussion

Photographic floral phenotype provided limited information about the relative probability of occupied climates outside the native training region. A loss of predictive skill also occurred within the native range. Consequently, poor transfer to introduced ranges alone cannot demonstrate a breakdown of niche conservatism following introduction. The distance contrast, differences in training coverage and potential changes in recording conditions prevent attribution of the additional loss to introduction. The 10% mixture result from the observer-only comparison should be reported as sensitive to geographic validation.

The continuous climate-volume comparison remains a distinct result. In C. vulgare, comparable floral phenotypes occupied a wider set of climates in the introduced range. This geographic control addresses whether the native association predicts the detailed allocation of observations across those climates. A change in occupied volume need not imply that the association itself changed as a consequence of introduction.

## Geographic control

For each species we converted localities to unit vectors on the sphere. A median split along the first principal axis of the native locations defined two geographic sets. We alternated the held-out side (A, B). No spatial bins, averaging of local records or trait categories entered the fit. Before training, we removed every candidate training observation within 200 km of any test record and all records from observers present in either destination. Both the distant native test and the introduced test used exactly the same remaining native records, native means and standard deviations. Each native record was evaluated once. Each introduced record was evaluated twice, once per native training set. The two results for introduced records are dependent. All 161,089 distinct observations enter evaluation. The distance filter changes the training population.

We evaluated the continuous phenotype-conditioned climate predictor against the empirical distribution of occupied climates in each destination, following [the observer-only benchmark](https://github.com/zuizui0223/azami/blob/2511db7bf80579d1c44515d25c723226268d132e/manuscripts/part2_native_transfer.md). At each candidate climate, training weights were proportional to a Gaussian climate kernel times the native record or observer weight. Their weighted mean similarity to the query phenotype, using a Gaussian kernel in three continuous traits, reweighted the candidate's baseline mass. We normalized over every candidate in the target sample. When native climate kernel effective size was under 20 we reverted to unconditional training weights before normalization. When trait effective size was under 20 we returned the target baseline. The supported subset includes queries passing both checks without changing the candidate pool. Effective size is a concentration diagnostic and cannot rule out extrapolation.

The same five WorldClim variables, bandwidths of 0.5 and 1 native SD, and mixture weights of 1 and 0.1 were retained from the previous analysis. We emphasize bandwidth 1 because it improved prediction in the earlier observer-only native check. This emphasis is exploratory. A 10% mixture means 0.1 times the conditional probability plus 0.9 times the species-only probability. It does not quantify the proportion of niche conservatism.

The score is the mean log ratio of probabilities assigned to the actual observation under the conditional and baseline predictors. Percentage changes are 100 times exp(score) minus 100. Observer-clustered intervals condition on the fit and target candidate pool, and omit spatial autocorrelation across different observers. The output paired contrast is introduced score minus native score for a given training sample. Its percent form compares the two geometric probability ratios. It is descriptive. Neither test distance nor climate availability was matched across ranges. Shared training, disjoint observers and the distance buffer do not make range status a randomized treatment. No inference on fundamental niches or causal effects of introduction follows.

## Reproduction

[Run 49929213000](https://github.com/zuizui0223/azami/actions/runs/49929213000) at commit 8f013c919a78f31ad652bd053ec030f506f7936c. Artifact 17060845259, SHA256 5f156daaf7cb0a7556cef44cbee71bcf733443d07e75b7d57310ac472a54406c. Original data remain in the protected source workflow. The aggregate package includes the previous observer-only results and the new matched-training results. Fold 0 corresponds to A and fold 1 to B. The previous and current analyses share observations.

Run the following commands with a C++ compiler, NumPy, pandas, SciPy and Matplotlib. The small numerical test compares the optimized predictor with the earlier implementation and an explicit full candidate matrix.

```sh
g++ -O3 -shared -fPIC -fno-math-errno geo_kernel.cpp -o geo_fast.so
python check_kernel.py
python verify_geo.py
python plot_geo.py
```
