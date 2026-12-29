# R1 and R3 | Density overlap and hypervolume geometry

## R1. Are heads more similar between taxa occupying similar climates?

Use probability overlap for the primary estimate. It retains the frequency of trait combinations. Jaccard gives a complementary answer about shared extent and ranks pairs similarly (Spearman 0.919). All four models passed 152 of 152 deletion refits.

| Floral response | Mean | Standardized slope | Difference in percentage points (95% deletion interval) |
|---|---:|---:|---:|
| KDE overlap | 39.0% | 0.0378 | +4.76 (2.77 to 6.75) |
| Jaccard | 30.3% | 0.0282 | +3.04 (1.27 to 4.81) |
| Fraction of smaller region shared | 73.8% | 0.0205 | +3.09 (−0.42 to 6.59) |
| Fraction of larger region shared | 34.6% | 0.0248 | +3.09 (0.67 to 5.52) |

Even a small region far from the other taxon's density peak can be entirely contained in a broad region. The fraction of the smaller region shared ranks pairs quite differently (Spearman 0.442 with KDE). The data support climate-associated resemblance but do not establish systematic nesting or a specific evolutionary mechanism. The Jaccard contrast remains positive at both 90% (+3.38 points) and 99% (+2.79 points) mass. These two estimates have no deletion intervals.

## R3. How much of the introduced range falls within native conditions and floral variation?

Use directional containment to describe the extent retained and probability overlap to describe frequencies. The 95% floral region of C. arvense is nested on the fitted grid and occupies 89.4% of native volume. C. vulgare has nearly equal volumes with modest non-overlap on both sides. Complete containment on this grid does not imply that every head lies inside the native region.

| Species | Space | KDE | Jaccard | Introduced within native | Native within introduced |
|---|---|---:|---:|---:|---:|
| C. arvense | Climate 5D | 8.5% | 14.7% | 22.2% | 30.2% |
| | Climate 3D | 24.8% | 33.1% | 50.7% | 48.9% |
| | Floral 3D | 95.6% | 89.4% | 100.0% | 89.4% |
| | Floral 3D, exterior | 95.1% | 87.4% | 99.9% | 87.5% |
| C. vulgare | Climate 5D | 11.0% | 13.7% | 17.0% | 41.8% |
| | Climate 3D | 38.0% | 31.5% | 37.8% | 65.5% |
| | Floral 3D | 93.8% | 91.4% | 95.1% | 96.0% |
| | Floral 3D, exterior | 95.6% | 92.0% | 98.5% | 93.3% |

Across 90, 95 and 99% regions, introduced-in-native containment was 98.7–100% and 94.1–97.2% for floral traits versus 13.0–37.7% and 12.0–26.0% for five-dimensional climate. The contrast persists with equal dimensionality. Absolute climate values depend strongly on the region threshold.

Median matched-depth floral KDE overlap was lower between ranges (95.5%, 93.9%) than in random native splits (98.2%, 97.9%) and higher than the median for native geographic holdouts (89.7%, 91.9%). The same ordering holds for Jaccard. Containment can remain near one even when frequencies change. These observations support substantial retention of floral variation across contrasting climates, with some redistribution.

## Methods and audit trail

Fixed [main snapshot](https://github.com/zuizui0223/azami/tree/3d7f3ae27fd5a8e659f7d1d2f40a786816992444). No new segmentation, measurements, taxonomic filters or R2 fits. The two analyses retain their own main cohorts. Their counts must not be added as independent observations.

- [R1 run](https://github.com/zuizui0223/azami/actions/runs/52544681737) · [script](../hv_r1.py). 157,493 observations, 241 taxa, 28,920 unordered pairs. Keep the original five-variable climate affinity predictor, count and geographic controls and species, section and spatial covariance. Standardize each floral response separately. The pp column is the fitted percentage-point contrast from affinity 0 to 0.9. Block deletion intervals use covariance refits at 95% mass only. Smaller-in-larger divides intersection by the smaller volume, larger-in-smaller by the larger. Neither defines a temporal direction.
- [R3 run](https://github.com/zuizui0223/azami/actions/runs/52544986744) · [script](../hv_r3.py). Native and introduced samples are 45,800 and 40,479 in C. arvense, 30,494 and 43,989 in C. vulgare. The comparison is between ranges, without longitudinal sampling. Climate3 uses three native climate PCs. Floral_exterior compares all native heads with introduced observations classified outside the historical native climate core. This label is inherited from the original background analysis.
- KDE overlap integrates the pointwise minimum of two normalized densities. Gaussian hypervolumes are highest-density regions of those same densities at 95% probability mass, with 90% and 99% sensitivity checks. Jaccard is intersection divided by union. Introduced-in-native is intersection divided by introduced volume. Reverse containment divides by native volume. These quantities describe volume, not fractions of individual records. Equal bandwidth (0.5 SD), 3D lattice spacing 0.25. Five-dimensional annual climate uses three importance-sampling batches of 32,768 points. Average metrics across batches. Between-batch ranges describe integration variability only.
- In benchmarks.csv the native side is the reference and the introduced side denotes the comparison sample, including native test samples. Random splits are 24 paired equal-depth draws per species. Geographic splits hold out eligible 20-degree native blocks against their complements with unequal sample sizes. These are descriptive comparisons.
- Run `python check.py` with pandas and NumPy in this folder to verify the aggregate tables. No individual records are published here.
