# Part II | Which climates do similar flowers occupy across ranges?

## Rationale

Part I examined how climatic and floral distributions covaried among native taxa. Here we follow a given combination of capitulum angle, corolla chroma and projected outline across ranges within a species. We ask how much of the climate distribution is shared at comparable floral phenotypes (R3), and whether a broader climatic distribution in the introduced range is confined to phenotypes that are more frequent there (R4).

## Results

### R3. Similar flowers occurred in different climates

We compared 74,637 observations of *Cirsium vulgare* (30,560 native and 44,077 introduced) and 86,452 of *C. arvense* (45,875 native and 40,577 introduced). With equal observation weights, native and introduced ranges shared 93.8% and 95.5% of their joint floral probability mass, respectively. At matched floral coordinates, the mean overlap of annual climate distributions was 37.5% in *C. vulgare* and 24.4% in *C. arvense*. Restricting comparisons to common environmental availability raised these estimates to 63.7–66.0% and 46.6–47.2%, respectively. Floral overlap describes the shared phenotype distribution. Conditional climate overlap describes the climates recorded around the same floral coordinates.

### R4. Climatic broadening extended to phenotypes less frequent in the introduced range

In *C. vulgare*, the 95% climate volume at matched phenotypes averaged 1.73 times its native value. The mean ratio was 1.12 under the 200 km availability adjustment and 1.11 using the full WCVP background. Under the latter adjustment, the ratio was 1.10 for phenotypes with higher relative density in the introduced range and 1.12 for those with lower density. Both groups had mean ratios above one under both background definitions and weighting schemes. Which group had the higher ratio depended on weighting. Equalizing local sample depth at 16 records per range in an unadjusted sensitivity analysis also yielded a mean ratio above one (1.53).

In *C. arvense*, the unadjusted mean ratio was 0.97 and the two adjusted estimates were 0.98 and 0.91. At equal depth the estimate rose to 1.11. The direction of the contrast therefore depended on sample depth.

## Discussion

A flower phenotype can be relatively uncommon in an introduced range while occurring across a wider set of climates there. In *C. vulgare*, the increase in occupied climatic volume extended across both sides of the floral frequency change. Yet the unadjusted conditional ratio (1.73) was close to the species-wide ratio (1.73). The wider set of climates occupied by the species as a whole could account for much of this pattern. The comparison does not establish a special ability of particular flowers to colonize new climates. Reduced contrasts after background adjustment also point to the importance of environmental opportunity.

The two ranges are contemporary samples. Geographic coverage, recording practices and smoothing can alter estimated densities and hide local differentiation. The estimates describe photographed floral appearances and occupied climates. They cannot identify historical change, physiological tolerance, adaptive evolution or individual specialization.

## Methods

We used all 161,089 eligible observations. We estimated continuous floral densities separately by species and range. At a floral coordinate, an observation's weight depends on proximity in the three standardized traits. We normalized the pointwise minimum of the two floral densities to define the shared distribution. Two sets of 64 integration points sampled this distribution. The points are numerical evaluations, not observations or predefined morphs. We required effective sample sizes of at least 20 records and 10 observers in each range for the full-data comparison.

For the primary analysis we used the archived PR288 conditional distributions on three annual climate PCs derived from five CHELSA variables. Gaussian kernel bandwidth was 0.5 in standardized units and the numerical feature-space step was 0.25. No geographic cells defined comparison units. We measured climate overlap by integrating the lesser density at each climate coordinate. We defined volume as the volume of the highest-density region containing 95% of the conditional probability. We averaged introduced-to-native ratios over supported evaluation points, retaining repeated points. We stratified by the sign of the difference in local floral probability density between ranges. The signs describe relative frequency across contemporary ranges.

We report record weights first. We checked equal total weight per observer, common availability using backgrounds within 200 km of records and across the full WCVP range, and an unadjusted equal-depth analysis. Background adjustment and equal-depth sampling were separate checks. Ranges across settings are descriptive sensitivity summaries. They are not confidence intervals.

### Five-dimensional sensitivity analysis linked to Part I

We additionally estimated normalized L2 affinity on all five WorldClim variables at 10 arc minutes. We used annual temperature, temperature seasonality, annual precipitation, precipitation seasonality and mean solar radiation. We retained each observation at its recorded location. We standardized traits and climates relative to each species' native observations. At 128 draws from the native three-trait Gaussian density, we weighted observations using a Gaussian trait kernel and calculated exact normalized inner products of five-dimensional Gaussian climate mixtures with bandwidth 0.5. For each pair of climate records the kernel contribution, up to a common constant, was exp(−squared distance / (4 × bandwidth²)). Summing the weights of identical climate vectors after conditioning preserves the full calculation. Each sampled coordinate received importance weight min(1, introduced floral density / native floral density). We applied the same effective-size thresholds as above. This calculation shares the affinity measure with R1 but changes the conditioning, standardization, climate source and comparison units. It tests sensitivity to the joint change in climate representation and data source. It does not isolate the effect of PCA or estimate a five-dimensional volume ratio.

| Species | Weights | Supported points | Marginal affinity | Conditional affinity |
|---|---|---:|---:|---:|
| C. vulgare | Record | 128/128 | 0.03866 | 0.03836 |
| C. vulgare | Observer | 123/128 | 0.03341 | 0.03362 |
| C. arvense | Record | 126/128 | 0.03549 | 0.03489 |
| C. arvense | Observer | 125/128 | 0.02958 | 0.02966 |

Conditioning on floral phenotype changed the mean affinity by less than 0.001 in each comparison. This descriptive result does not establish equivalence. Normalized L2 affinity is not a percentage of probability overlap and should not be numerically compared with the three-PC overlap measure.

## Figure legend

A, mean overlap of conditional annual climate densities. B, mean ratio of introduced to native 95% climate volumes. C, corresponding ratios for floral coordinates with higher or lower relative density in the introduced range. The dashed line denotes equal volumes. Values are numerical averages over supported points, not estimates for separate morph categories.

## Supplementary analysis

The earlier [27-state analysis](https://github.com/zuizui0223/azami/blob/45444922420ae3f7c4ca47a8a6ebfc00b94e4ac1/manuscripts/part2_flower_profiles.md) provides a categorical illustration only. Neither state membership nor geographic bins enter the continuous comparison. The [state permutations](https://github.com/zuizui0223/azami/blob/b0fbcf4888b5369aa6a99d2e849a629e16725d0f/docs/part2_nested_state_nulls.md) show why counting states with greater variance alone is insufficient evidence of a phenotype-specific mechanism.

## Reproduction

The primary comparison reuses the verified [PR288 aggregates](https://github.com/zuizui0223/azami/pull/288) (artifact 16612029037) and checks shared mass against PR253 (16406393991). The five-variable analysis was fit from the protected sources in [run 49834325936](https://github.com/zuizui0223/azami/actions/runs/49834325936), commit 6b6cdb87ef4c874a31202c971de95627b56644ad, artifact 17017308381. In the accompanying bundle, run python test.py, python audit.py and python plot.py with NumPy, SciPy, pandas and Matplotlib. The rep code −1 denotes the pooled result. The lower and upper columns in geometry.csv count unsupported evaluation points as all unexpanded or all expanded, respectively. They describe uncertainty at the sampled points only.
