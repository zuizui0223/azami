# R1 — focused supplementary analyses

The adopted variance partition and PR205/206 density-overlap models are unchanged. Block-deletion refits are part of their original uncertainty assessment, not additional sensitivity models. The three checks below address distinct threats to interpretation; all are based on the same observational source, not independent replications.

## S1. Sensitivity to the projected outline proxy

The archived outline aspect ratio is rotation sensitive. We marginalized it out of the original three-dimensional KDEs, retaining the same observations, feature scales, bandwidth, geographic support and covariance specification. The two-dimensional outcome has its own standardization; differences in standardized coefficients do not identify a contribution of outline.

| Comparison | Taxa | Three-trait density β [95% deletion interval] | Angle + chroma density β [95% deletion interval] |
|---|---:|---:|---:|
| Among taxa, whole range | 242 | .037184 [.019746, .054621] | .044043 [.022776, .065309] |
| Within taxa, local regions | 78 | .022541 [−.072680, .117762] | .027606 [−.057503, .112716] |

The within-taxon variance fraction also remains predominant without outline (65.50% [61.53, 69.54], versus 70.47% with all three traits). The qualitative conclusions persist; this check is not calibration of image-referenced angle or photographic chroma against field measurements.

## S2. Sparse taxon sampling

We retained the three-trait specification and restricted the whole-range model to the 81 taxa with at least 40 observations (156,114 observations, 3,240 taxon pairs, 27 modeled blocks). The coefficient was .034072 [−.007229, .075373] in the same full-cohort reference units, compared with .037184 [.019746, .054621] for all 242 taxa. All 27 deletions were valid. The point estimate is similar but the interval includes zero; the restriction changes taxonomic composition and precision, and does not establish sampling robustness.

[S1–S2 complete source results](../../analysis/v5/results/r1_measurement_support_validation/RESULTS_20261209.md). The additional crossed two-trait/sparse-roster fits and repeated HDR fits are preserved there, including the incomplete deletion intervals, but are not required additional paper analyses.

## S3. Geographic record support

PR205 was repeated after removing each of three historical geographic folds, reconstructing the climate and phenotype distributions and comparing with the full observations restricted to the same retained taxon roster.

| Deleted fold | Retained taxa | Original matched-roster density β | Fold-deleted density β |
|---|---:|---:|---:|
| 0 | 174 | .032992 | .020295 |
| 1 | 204 | .047349 | .042260 |
| 2 | 191 | .038642 | .037628 |

The density-overlap signs remain positive but attenuate in all three comparisons. The matched rosters and pair reference units differ from the original 242-taxon analysis. These are descriptive geographic-support sensitivities, not three independent regions, new confidence intervals or proof of independence from geographic sampling. [Complete geographic results](../../analysis/v5/results/r1_dyadic_spatial_phylogenetic/GEOGRAPHIC_SUPPORT_RESULTS_20261209.md).

## Secondary indicators and interpretation boundaries

The original 95% HDR Jaccard analysis is a secondary geometric indicator: among taxa .030027 [.014088, .045966]; within taxa .018866 (conditional model interval [−.161436, .199169], complete deletion interval unavailable: 24/25). The original genuine nuclear-tree panels remain inconclusive (among NA41/Japan12, within NA26; Japan within3 insufficient). The known-section subset's descriptive variance partition is 75.59% within taxa, 21.01% among taxa within sections and 3.39% among sections (100 taxa, a separate denominator). Neither historical sections nor these small regional tree panels establish global phylogenetic independence.

Earlier broad-region median analyses indicated positive climate correspondence at some supports; PR209's common-region comparison did not resolve a within/among slope difference. These results delimit the interpretation of PR206, not its replacement. They are preserved in the [exploratory history and complete source links](R1_EXPLORATORY_HISTORY.md), including numerical failures and nulls. They need not be presented as additional robustness tests of the adopted estimands.

The scope remains observed photographic distributions; sparse records, measurement conditions, domain medians not necessarily from the same head, conditional covariance uncertainty and incomplete global phylogeny limit inference. No historical convergence, adaptive radiation, genetic variance or difference between hierarchical slopes is established. No further sensitivity exploration is planned.
