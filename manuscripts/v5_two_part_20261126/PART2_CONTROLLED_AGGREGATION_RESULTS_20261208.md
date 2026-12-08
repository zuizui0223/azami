# Controlled raw-record aggregation audit — verified 2026-12-08

## Execution and verification
[Run 47955572681](https://github.com/zuizui0223/azami/actions/runs/47955572681), source 79ea8da4da35faea2385d106d16adb2709ceced2; primary and sensitivity jobs success. Primary artifact 16119334326 (168000 bytes), SHA256 d42a0c0514801c20abd62a326e221dcc66a0cd60cefb4b56696a6fe6e41b43cd; sensitivity artifact 16120113424 (21784 bytes), SHA256 6fd415d83e845bc8a31dd37f26a2dc2d63fd2fb5311278b8b67e2961d26310aa. Both downloaded hashes match GitHub and ZIP CRCs pass. Separate local Python aggregate audit recalculated both directional volume shares, Jaccard, union and volume-ratio identities; all 13 factorial/weighting contrasts for each of 18 settings, fixed native/comparison cutoffs within each pairing family, variance and covariance decomposition, all 796 block-resample rows and 52 interval quantiles, actual-record membership arithmetic. Primary 32 geometry, 64 half, 4 contrast, 24 variance, 24 covariance, 16 membership, 54 local rows; sensitivity 112 geometry, 224 half, 14 contrast, 72 variance, 72 covariance rows. All volume estimates valid. Minimum volume ESS primary 5929.99/sensitivity 1674.02. Maximum absolute importance mass discrepancy .006694; maximum absolute sharing difference between MC halves .022402/.037229. Aggregate verification, not independent ecological replication or new source refit. No new P values; interval endpoints are conditional descriptive uncertainty, not simultaneous intervals over all exploratory endpoints.

## Fixed estimands
Raw joint-QC cohorts: CA 45875 native/10182 raw-core95 novel (404 old-core95 novel), CV 30560/13536 (4956). Primary 1-degree cell support: CA native 1488 cells, raw novel 452, old novel 79; CV native 1213, raw novel 650, old novel 330. Climate labels assigned to original observations before aggregation; not the historical original cell cohort. Fixed raw-native scales, same full Gaussian KDE h=.5 and 95% HDR, same common proposal (32000 queries) in each factorial set. A cell medians, B all observations with equal total occupied-cell weight, C all observations equally weighted, D equal cell weight plus equal observer weight inside cell. Cells are geographic weighting/aggregation units, not populations; observations are image-derived head-trait summaries, not independent organisms. A/B isolates the distribution-to-median representation change with fixed occupied cells, B/C changes the target geographic weights. Does not isolate old R truncated Gaussian sampling, old cohort thinning or all historical scale changes.

## 1. Crossed aggregation
Comparison volume shared with native HDR (first letter native; second novel):
| Species / boundary | AA | AB | BA | BB | CC | DD |
|---|---:|---:|---:|---:|---:|---:|
| CA raw | .999447 | .535950 | 1 | .989226 | .997911 | .984979 |
| CA old | .803852 | .518075 | .943568 | .901313 | .940018 | .901502 |
| CV raw | .867179 | .441099 | 1 | .936000 | .986136 | .937034 |
| CV old | .791198 | .451599 | .999617 | .912276 | .985242 | .914294 |

Symmetric two-factor contributions (average marginal effects across other factor levels), plus BB→CC weighting:
| Species / boundary | Restore native variance | Restore novel variance | BB−AA | CC−BB | CC−AA |
|---|---:|---:|---:|---:|---:|
| CA raw | +.226914 | −.237135 | −.010221 | +.008685 | −.001536 |
| CA old | +.261477 | −.164016 | +.097461 | +.038704 | +.136165 |
| CV raw | +.313861 | −.245040 | +.068821 | +.050136 | +.118957 |
| CV old | +.334548 | −.213470 | +.121078 | +.072966 | +.194044 |

Conditional 97.5% percentile intervals (199 paired spatial-block draws each):
- CA raw native [+ .146740,+.305255], novel [−.281943,−.153405]; total aggregation [−.047672,+.091681]; weighting [−.073819,+.065247]; total CC−AA [−.082795,+.122847].
- CV raw native [.217401,.442171], novel [−.277121,−.165021]; total aggregation [−.036260,.242457]; weighting [.006176,.095107]; total [.016487,.298134].
- CA old native [.129809,.328478], novel [−.230044,.011144]; total aggregation [−.049280,.228280], weighting [−.008001,.077078], total [.002334,.271672].
- CV old native [.209630,.457441], novel [−.243485,−.152004]; total aggregation [.005721,.282839], weighting [.027939,.117701], total [.070467,.356350].
The native and introduced effects are strongly interactive; neither contribution is a uniquely causal parameter. Raw-definition CV net aggregation is uncertain despite robust signs of opposing average effects. The weighting contribution has positive conditional interval for CV, not CA. Under old label CV difference 19.4 pp broadly matches historical raw vs cell difference, but old AA .791198 is NOT the original R cell estimate .815296. Do not assert complete explanation of the historical difference.

## 2. Why the overlap changes
Equal-cell native trait variance within 1-degree cells accounts for CA chroma/angle/outline 60.24/65.42/65.97%; CV 66.83/69.42/69.27%. Raw-core95 novel side CA 68.03/68.73/68.93%; CV 57.70/60.36/60.58%. This is spatial variance decomposition of observed trait measurements around cell means, not genetic variance, individual plasticity, or repeated-measures reliability. Median effects include covariance changes; no causal explanation of within-cell variance.
Native and novel volume increases AA→BB: CA 51.960→122.109 and 38.178→96.950; CV 50.591→116.511 and 56.304→114.693. These are standardized 3D volume units, no cross-species biological comparison of volumes. Both sides' densities expand, not only native. Actual same novel observations inside native HDR A→B→C: CA 91.46→97.98→98.13%; CV 88.49→97.67→98.12%; B membership weighted by equal novel cell mass 98.30/97.72%. Geographically balanced sharing is therefore not just a median/volume artifact.

## 3. Pre-fixed sensitivity
All seven raw-core95 alternatives per species retain positive native-side and negative novel-side average effects. Equal-cell BB ranges CA .938225–1 and CV .878296–.973564; old-label primary BB .901313/.912276. At equal-area 50/100/200 km BB CA .9995/.9903/.9653, CV .9486/.9526/.9379. DD remains high (CA .933375–.999523, CV .871114–.973532); CC generally higher. No significance search or selective setting. Geographic weighting is a target distribution over observed locations, not an unbiased correction for missing populations, habitat area, phenotype-dependent observation, or repeated photographs.

## 4. Frequency redistribution (R4)
Exact same local support and native quantiles per boundary, raw traits preserved. Shared stratum/class equal mass first, then equal occupied-cell mass within stratum/class (not same as pooled B across range; this is a local standardized comparison). Descriptive low-chroma frequency:
| Species / boundary | Record-weighted | Equal stratum/class + record | Equal stratum/class + cell |
|---|---|---|---|
| CA raw | 16.968→21.369% | 17.636→17.059% | 17.066→15.563% |
| CV raw | 17.486→16.509% | 18.584→13.399% | 17.190→10.350% |
| CA old | 16.405→14.177% | 21.273→9.705% | 20.225→8.484% |
| CV old | 16.771→15.580% | 16.546→13.791% | 13.515→10.029% |
| CA density surplus | 19.304→17.645% | 20.815→13.766% | 19.188→12.954% |
| CV density surplus | 14.889→16.966% | 15.819→16.167% | 15.146→12.758% |
The equal-stratum/cell comparison has a negative point contrast in both species across all three boundaries. This is descriptive; no p values or confidence intervals added, no selection/fitness claim. In raw CV conditional chroma quadratic becomes −.196717 under shared stratum/cell weights (record −.058268), but alternate boundary and other shape terms vary; earlier unweighted trait-block tests remain unsupported. Frequency contrasts depend on target location weighting and class composition; not a universal directional shift. Do not interpret post-result target choice as confirmation.

## Decision
Retain the full raw-record equal-cell target B as a scientifically interpretable geographically standardized repertoire, with A and C/D as contrasting estimands. Large observed trait-space sharing persists under B and across fixed sensitivities, but exact near-total sharing depends on target. Main remaining task: apply B consistently to same-cohort climate versus trait geometry and climate PCA-env reference, retaining fixed raw-core95 labels as the direct weighting comparison and a separately reported B-derived boundary as sensitivity. No new empirical conclusion until verified. Previous regional analysis establishes large same-record climate–trait gaps under record/observer/density weights, not yet this specific B weight. No existing manuscript/poster/main changes; no protected data exports.

## Additional aggregate-only interpretation: two-directional overlap and central chroma representation

Reopened the already successful primary artifact 16119334326; SHA256 d42a0c0514801c20abd62a326e221dcc66a0cd60cefb4b56696a6fe6e41b43cd and ZIP CRC verified again. No refit. From geometry.csv and bootstrap.csv, B/B comparison-volume sharing and conditional 97.5% percentile intervals (199 draws, descriptive), reverse-direction sharing and volume ratio:

| Species / climate boundary | Novel share | Conditional 97.5% interval | Native share | Novel/native volume ratio | Jaccard |
|---|---:|---:|---:|---:|---:|
| CA raw | .989226 | [.906238,.999151] | .785408 | .793962 | .778747 |
| CA old | .901313 | [.787817,.978090] | .768177 | .852286 | .708579 |
| CV raw | .936000 | [.860794,.966567] | .921396 | .984397 | .866787 |
| CV old | .912276 | [.837391,.955770] | .900132 | .986689 | .828426 |

High overlap relative to novel volume does not imply the entire native repertoire is observed in novel climates. In CA the reverse-direction share is appreciably lower; CV point estimates are more symmetric. No direct species contrast or evidence of temporal trait-volume contraction.

The local geographic target (equal stratum/class mass, equal occupied-cell mass within class) gives the following chroma frequency differences (novel minus analogous, percentage points; middle is 100 minus low and high). From local.csv, no new hypothesis tests:

| Species / climate definition | Low | Middle | High |
|---|---:|---:|---:|
| CA raw core95 | -1.502617 | -0.492768 | +1.995385 |
| CA old core95 | -11.740476 | +3.299485 | +8.440991 |
| CA density surplus | -6.233161 | +15.731866 | -9.498705 |
| CV raw core95 | -6.839137 | +11.870706 | -5.031569 |
| CV old core95 | -3.485649 | +3.805846 | -0.320197 |
| CV density surplus | -2.387548 | +4.209460 | -1.821912 |

CV shows descriptive depletion of both chroma tails under all three definitions with this specific target; quadratic conditional coefficients are negative (-.196717/-.059572/-.116246), but not newly tested. CA low tail is negative in all three, high tail changes direction. No universal high-chroma enrichment or established stabilizing selection; data measure contemporary photographic phenotype representation. This is not a direct estimate of fitness or an independent confirmatory result. All earlier raw-weighted nulls and differing directions remain. Next bridge run 47957075048 is in empirical calculation as checked; prepared independent aggregate verifier `analysis/v5/audit_part2_geographic_standardized.py`. Do not claim new bridge results before completion and artifact audit.
