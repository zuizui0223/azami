# Floral colour and the climatic breadth of introduced thistles

## Part II | Results and discussion draft

### Do floral traits associated with climate across taxa distinguish the climates occupied within species?

Part I identified associations of capitulum orientation with annual precipitation and solar radiation, and of corolla chroma with precipitation seasonality. We asked two questions within each of two species. Do contrasting flowers occur in places with different mean climates? Does one end of a floral trait distribution account for a disproportionate increase in climatic breadth in the introduced range?

We analysed 74,637 observations of *Cirsium vulgare* (30,560 native and 44,077 introduced) and 86,452 of *C. arvense* (45,875 native and 40,577 introduced). We report record-weighted estimates with 95% spatial multiplier intervals based on 5° blocks unless otherwise indicated. Climatic breadth denotes variance, or the sum of variances across climate axes.

### Climatic centres and breadth diverged along the chroma gradient

In introduced *C. vulgare*, high-chroma capitula occurred at sites with lower precipitation seasonality than low-chroma capitula. The difference was −0.350 native standard deviations (−0.586 to −0.102). Across the full chroma gradient, precipitation seasonality decreased by 0.155 native standard deviations per native standard deviation of chroma (slope −0.155, −0.230 to −0.067). The sign contrasted with the positive cross-taxon pattern in Part I. The association persisted under equal observer weighting and with 10° blocks. Within 1° cells, however, the slope was close to zero (0.0008, −0.0026 to 0.0050). The negative association thus arose mainly across locations. The native slope was also negative (−0.049, −0.074 to −0.022). Support for a change in slope between ranges varied with block size and weighting.

Despite the difference in climatic centres, both ends of the chroma distribution spanned a much wider range of precipitation seasonality in the introduced range. The introduced-to-native variance ratio was 6.84 (3.82–10.61) for the low-chroma group and 6.44 (3.12–10.29) for the high-chroma group. Their high-to-low ratio was 0.94 (0.72–1.18), or 0.98 (0.77–1.20) under equal observer weighting. These intervals allow moderate differences in either direction. In *C. arvense*, the corresponding high-to-low ratio was 1.04 (0.81–1.37), and the introduced range showed no clear association of chroma with precipitation seasonality (0.001, −0.063 to 0.054).

### Orientation and climate

In introduced *C. vulgare*, larger image-referenced capitulum angles were associated with lower solar radiation (−0.041, −0.065 to −0.019), consistent in sign with Part I. This association was weak within 1° cells. The ratio of radiation variance ratios for high versus low angles was 0.98 (0.87–1.10). For annual precipitation, the corresponding ratio was 1.20 (1.05–1.32). Evidence for this difference weakened with equal observer weighting and 10° blocks (1.18, 0.99–1.41). Only one of four settings excluded unity after adjustment for the three pairs. In native *C. arvense*, the angle–precipitation slope was negative (−0.032, −0.058 to −0.011), opposite in sign to Part I.

### Interpretation

The strongest contrast concerns precipitation seasonality. Flower colour distinguished the average climate of sites occupied by introduced *C. vulgare*, yet both colour classes occupied much broader climatic distributions than their native counterparts. This distinction helps interpret the earlier three-trait analysis. All 27 floral states spanned broader multivariate climates in introduced *C. vulgare*, an outcome also recovered in 999 of 999 range-wide permutations under record weighting and 996 under equal observer weighting. The changes in climatic breadth therefore provide little evidence that a particular floral state disproportionately occupied the wider range of climates.

The broad-scale colour association could arise from geographic differences in the distribution of plants, flowering dates or photographic sampling. The within-cell estimates restrict the climatic gradient and cannot by themselves identify a mechanism. Contrasts with Part I involve different units, climate products and estimands. A formal test of a reversal across scales would require a common model. These observations compare present-day occupied climates and cannot establish evolutionary change, physiological limits or equivalent breadth across phenotypes.

### Figure legend

A, univariate regressions of climate on continuous traits, scaled to native standard deviations. B, introduced-to-native climatic variance ratios for the lower and upper tails of each trait. C, upper-tail ratio divided by lower-tail ratio. Dashed lines show zero slope or equal variance ratios. Intervals are pointwise. Both ratio panels use logarithmic scales.

## Climate distributions conditional on floral traits

We asked whether floral traits associated with climate across taxa also distinguished the centres and widths of occupied climate distributions within species. We examined three pairs identified in Part I. These linked image-referenced capitulum angle to annual precipitation and solar radiation, and corolla chroma to precipitation seasonality. Because Part I motivated these contrasts and the underlying observations overlap, we treat them as exploratory. The direction of regression, scale of analysis and climate product differ from Part I.

We used WorldClim 2.1 monthly normals at 10 arc minutes. We calculated annual precipitation by summation, solar radiation by averaging monthly values, and precipitation seasonality as 100 times the population standard deviation of monthly precipitation divided by one plus the monthly mean. We standardized each variable using its species-specific native mean and standard deviation. Within each species and range, we regressed climate on one continuous trait at a time. We also subtracted weighted cell means from each variable before regression to estimate associations within 1° and 5° cells. We used separate fits for each pair. These marginal slopes need not represent independent environmental effects.

For each trait, observations below the native 20th and above the native 80th percentile defined the two tails. We applied identical thresholds in both ranges. We estimated the introduced-to-native ratio of climatic variance in each tail. Their quotient measures how much more or less the upper tail expanded relative to the lower tail. This is a comparison of current ranges. It does not track populations through time or control for environmental availability.

We used 1,999 independent exponential multipliers per spatial block and range, retaining the same draw across estimates from each range. We compared record weights with equal total weight per observer within each range, and 5° with 10° blocks. The native reference scales and thresholds remained fixed. Contrasts and ratios were computed inside each draw. We report central 95% intervals and include Bonferroni intervals for the three pairs within each fixed combination of species, metric, range contrast, weighting and block size (98.33% per pair). This adjustment does not cover all exploratory comparisons. Grid cells vary in area. The method assumes that blocks are sufficiently independent and does not account for individual observers spanning multiple blocks.

## Reproduction and provenance

[Run 49773967953](https://github.com/zuizui0223/azami/actions/runs/49773967953), commit 47fdea87414b22668c5fe21c929dd03aea5e3e17, artifact 16984774985, SHA256 4f3cb107651838b08625965f3820d45f2857503989984b2a90341eb98a4b5985. The archive output.zip contains 672 aggregate rows. baseline.zip retains the previous nested null results from [run 49771475800](https://github.com/zuizui0223/azami/actions/runs/49771475800). The 24 matching precipitation variance estimates across both ranges and their differences agree within 1e−9. Run python test.py, python audit.py and python plot.py using numpy, pandas and matplotlib. The raw-data module axes.py is analysis/v5/trait_axis_breadth.py in GitHub. contrasts.csv reports record-weighted 5° estimates with 95% intervals. Its checks column shows the signs supported by the wider intervals in record 5°, record 10°, observer 5°, observer 10° order. A dot marks an interval containing the reference value.
