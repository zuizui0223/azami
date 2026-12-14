# Part II: coordinate–trait regional and spatial results (2026-12-14)

## Status

Completed on the unchanged original-data cohort without reading observer columns or applying observer-based selection, weighting, or thinning. Same-coordinate records were retained. This branch contains descriptive coordinate–trait work; climate sorting lag remains untested.

- Original coordinate/trait inventory: [run 49182923391](https://github.com/zuizui0223/azami/actions/runs/49182923391), calculation commit f1878a751234fada5d961215864237d164a69884.
- Global distance calculation: [run 49212469775](https://github.com/zuizui0223/azami/actions/runs/49212469775), commit b7974daef6f2405acc0601ce2a00f5ef5df46d70; artifact 16717720399.
- Exact short-distance calculation: [run 49214184978](https://github.com/zuizui0223/azami/actions/runs/49214184978), commit 4773f22b484141696a5d2f3d0657f751ab786ea1; artifact 16717378330.

All three jobs succeeded. Artifacts were downloaded and checked against the API SHA-256 digest, CRC and aggregate-only allowlists.

## Cohorts and measurements

There are 297,622 wild observations with usable coordinates and known native/introduced status. Regional marginal summaries use all valid observations for the relevant trait. The distance and joint variance calculations use 161,089 observations with all three traits:

| Species | Native joint records | Introduced joint records |
| --- | ---: | ---: |
| Cirsium arvense | 45,875 | 40,577 |
| Cirsium vulgare | 30,560 | 44,077 |

Traits are archived observation-level medians of image-derived Lab chroma, image-referenced head-axis angle, and rotated-mask height/width. These are not necessarily three measurements of the same head or independent plant. The angle is relative to image-up, not gravity. Reported frequencies describe the archived observations.

## Regional marginal result

For C. vulgare chroma, the native and introduced valid counts are 37,104 and 52,706, respectively. These counts differ from the joint cohort above.

| Region | Chroma-valid records | Mean chroma |
| --- | ---: | ---: |
| Native all | 37,104 | 29.332467 |
| Native Europe | 35,258 | 29.478965 |
| Native temperate Asia | 1,831 | 26.513677 |
| Introduced all | 52,706 | 31.445311 |
| Introduced North America | 42,922 | 31.893075 |
| Other introduced regions pooled | 9,784 | 29.480991 |

North America accounts for 81.44% of introduced chroma-valid records. Its mean exceeds native Europe by 2.414110; other introduced regions pooled exceed Europe by 0.002026. Native Europe exceeds native temperate Asia by 2.965288.

The global introduced-minus-native mean difference is 2.112844. Decomposition around the same global native mean gives 2.085273 from the North American weighted term and 0.027571 from the remaining introduced weighted term. This is an arithmetic description of record composition, not a causal attribution. Similar pooled means do not establish identical distributions or no differences in each component region.

## Spread and geographic arrangement

Each trait is standardized by its species' native-all joint-cohort mean and sample SD (ddof=1). The native variance sum is therefore 3.

| Species | Introduced chroma variance | Introduced angle variance | Introduced outline variance | Introduced variance sum | Change from native variance sum |
| --- | ---: | ---: | ---: | ---: | ---: |
| C. arvense | 0.880432 | 0.921557 | 0.864738 | 2.666727 | -11.11% |
| C. vulgare | 1.064365 | 0.988449 | 0.990706 | 3.043520 | +1.45% |

This is a sum of standardized marginal variances, not trait-space volume, entropy, genetic diversity, or a covariance-based organization statistic.

The geographic statistic is half the mean squared standardized three-trait difference in a distance bin, divided by the relevant group's sample variance sum. Its analytic expectation under a uniformly chosen distinct-record pair is 1. Group-specific denominators differ, so relative values must not be read as absolute differences.

The global calculation draws 2,000,000 valid distinct-record pairs per group with replacement among pairs. Only 111–419 draws occurred below 1 km. To resolve that numerical limitation, all unordered pairs below 10 km were enumerated with the same records, native scaling, groups, Haversine distance, and original distance bins. No threshold or cohort was changed.

### Exact joint relative semivariance

| Species | Group | 0–1 km value | Exact unordered pairs | 1–10 km value | Exact unordered pairs |
| --- | --- | ---: | ---: | ---: | ---: |
| C. arvense | Native all | 1.002692 | 91,909 | 1.088351 | 1,146,140 |
| C. arvense | Introduced all | 1.075428 | 161,781 | 1.139556 | 1,396,955 |
| C. arvense | Native Europe | 1.004417 | 83,678 | 1.088770 | 1,047,277 |
| C. arvense | Introduced North America | 1.075593 | 160,736 | 1.139711 | 1,388,043 |
| C. vulgare | Native all | 0.969132 | 31,214 | 1.045273 | 380,681 |
| C. vulgare | Introduced all | 0.937991 | 96,811 | 1.004560 | 1,010,606 |
| C. vulgare | Native Europe | 0.968617 | 30,239 | 1.046898 | 371,183 |
| C. vulgare | Introduced North America | 0.934753 | 78,078 | 1.003736 | 827,191 |

The four disjoint species-by-range groups contain 4,316,097 unique unordered pairs below 10 km. Europe and North America are subsets of the all-range groups, not independent replicates.

At 0–1 km, the introduced relative value is higher for C. arvense and lower for C. vulgare. The same directions occur in the Europe–North America comparison. An example of why the denominator matters: C. arvense's unnormalized native-standardized semivariance is 3.008075 native versus 2.867872 introduced, whereas the relative values are 1.002692 versus 1.075428. Do not call the introduced absolute difference larger.

Across the fixed 10–5,000 km bins, whole-range joint relative values range from 0.973527 to 1.040330, with no simple increasing distance curve. This statement comes from the distance-bin table, not the overall mean (which is approximately 1 by the estimator's finite-roster identity). Some far-tail bins have few draws; native C. arvense above 10,000 km has only 30 draws.

The former sampled native C. arvense 0–1 km value 0.766106 becomes 1.002692 under exact enumeration. The original Monte Carlo artifact is preserved; exact values supersede only its first two distance bins. They are not averaged with the original random draws.

## Interpretation for Part II

The current descriptive organization is:

1. R3: native and introduced ranges broadly share the observed phenotype distribution, as documented in the existing [unconditioned density-overlap result](https://github.com/zuizui0223/azami/blob/3471c4400cd16b7d6b1733c248bab99e0314c3d2/analysis/v5/PART2_UNCONDITIONED_NICHE_PHENOTYPE_RESULTS_20261210.md). Its overlap values 0.954772 and 0.937607 describe smoothed frequency distributions, not a transported repertoire-area percentage.
2. R4: frequencies, spread and geographic arrangement differ among species and regions. C. vulgare's pooled chroma shift is strongly represented in North American records, and short-distance relative patterns differ between the two species.

These results neither adopt nor reject delayed climatic sorting. Geographic distance is not climatic distance; the sum of marginal squared trait differences is not an omnibus test of trait-combination or climate–phenotype organization.

No biological confidence interval or p value was estimated. Monte Carlo SE describes pair-integration error conditional on this fixed record set. Exact enumeration removes that numerical pair-sampling error in the first two bins; it does not establish biological independence.

## Verification and durable outputs

- Global synthetic pair-identity review: 417 assertions passed.
- Exact KD-tree versus exhaustive artificial-pair-set review: 224 assertions passed; all 13,356 accepted pairs matched, with no duplicate pair.
- Global aggregate/provenance arithmetic review: 7,322 assertions passed.
- Exact aggregate/provenance arithmetic review: 1,051 assertions passed.
- Final narrative numbers and cohort/denominator distinctions were checked independently.

Global artifact SHA-256: 854928384bd388a2735f3b087297aba0f7c4cfb4fd71140aefbaef81fde4991d.

Exact artifact SHA-256: 7b148c5350e997c54eddc0c404150c907bd9fb088117896af4beb49bd2def01b.

All published outputs are aggregate tables, figures and receipts. Protected original coordinates, observation/photo IDs, and row-level trait data remain excluded.
