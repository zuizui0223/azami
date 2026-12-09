# Part II — Gaussian hypervolume membership of observed cells (2026-12-03)

**Decision:** The geometry-first bridge succeeds. In both species the majority (over 90%) of introduced cells outside the estimated native climatic support lie inside the native photographic trait support. C. vulgare also exhibits a weak positive within-region association between continuous climate and trait density rarity. These findings reproduce the earlier kNN pattern with a different operational novelty measure, not independent biological replication. They directly connect the geometric results and observations. They do not demonstrate selection on standing genetic variation.

## 1. Computation and audit

- [Fixed design](PART2_GAUSSIAN_MEMBERSHIP_DESIGN_20261203.md).
- [Independent Gaussian density integration and 32 geographic splits](https://github.com/zuizui0223/azami/actions/runs/47007779889), code commit `d8281557a39485bfebf789ab8623ffb2e07a51a4`, job 143917441731 success. Artifact 15673766967, 16,825 bytes, SHA-256 `b0ad86832341e7d8f48b1be5e1c8c5b5abc54bc7eb36b88cea4a7e29032a875f`.
- [Original R object reconstruction](https://github.com/zuizui0223/azami/actions/runs/47008130763), code commit `770b95c2bc01db22681ed6a0c4f59f4cc61dc509`, job 143918639301 success. Artifact 15673654139, 4,551 bytes, SHA-256 `e3d4b2b5b4c1a22f9f2f8fdd468892db3791b469d7cbb485600b84a97d2a2d1a`.
- Downloaded ZIPs match both exact SHA-256 digests and CRC checks. Gaussian rows: joint64, rank6, thresholds138, profiles128, core membership8, kNN support32/tests4. R rows: joint8, core8, density boundary6, original geometry4. Local audit: all category count/mass identities and conditional fractions match; both core-membership counts agree exactly; primary two-species Holm correction matches; residual squared-contribution fractions sum to one within each space/group. All 128 profiles passed the preset minimum support gates. No original cell records exported.
- R replay reproduced all original four comparison rows with maximum absolute numerical difference 0 (R hypervolume 3.1.7, same seed/bandwidth/content/sample budget/set cap). Exact Gaussian density evaluations at 100 retained random points per object agree with stored package values up to a constant factor, maximum absolute log discrepancy 1.87e-14. Classification uses the minimum retained density as an approximate continuous cutoff plus the original three-bandwidth domain restriction; not exact point-in-set membership of the stochastic set cloud. Separate Python integration uses 95% Gaussian mixture probability content within the union of 3h balls, h=.5, in native reference SD units. It independently approximates the mathematical density boundary and not the identical numerical set-operation implementation.

## 2. Full reference: same observed cells in both spaces

The aligned 1° complete-head cell medians use native CA 1366/CV 1113 reference cells and 860/1139 introduced cells. Raw five-axis climate HDR and three-axis trait HDR (no background correction). One cell one vote.

| Species | Climate familiar, trait familiar | Climate familiar, trait novel | Climate novel, trait familiar | Both novel |
|---|---:|---:|---:|---:|
| C. arvense | 747 (86.86%) | 20 (2.33%) | 90 (10.47%) | 3 (0.35%) |
| C. vulgare | 645 (56.63%) | 21 (1.84%) | 445 (39.07%) | 28 (2.46%) |

Among raw-climate-novel cells, R reconstructed density boundary: CA 90/93 = 96.77%; CV 445/473 = 94.08% trait-familiar. Independent Gaussian full native reference: 78/81 = 96.30%; 404/428 = 94.39%. Independent MC repeat: 79/82 = 96.34%; 402/425 = 94.59%. Untruncated full Gaussian sensitivity: 63/66 = 95.45%; 366/388 = 94.33% (repeat CV 363/386 = 94.04%). The climate-novel denominators differ by numerical boundary estimation and domain convention; classifications are not claimed identical. Full native reference estimates have no separate geographic bootstrap confidence interval. Do not conflate raw-climate novelty with the background-corrected PCA-env core.

## 3. Geographic native-heldout calibration

Original 32 fixed geographically disjoint train/heldout splits (256 native reference and 128 native heldout cells each). Native scaling and fixed h=.5 in each split; density threshold estimated from the training reference, not calibrated to force 95% of held-out observations inside. Counts below are pooled cell-draws, not independent or unique cells.

| Species | Introduced climate-novel cell-draws | Trait familiar within them | Conditional fraction | Heldout native analogous conditional fraction |
|---|---:|---:|---:|---:|
| CA | 5,916 | 5,689 | 96.16% | 434/489 = 88.75% |
| CV | 20,645 | 19,240 | 93.19% | 620/638 = 97.18% |

Untruncated density sensitivity 96.31% / 93.03% in introduced. Heldout values show finite reference coverage and geographical differences; they are descriptive benchmarks, not a test of superiority/equivalence. The Gaussian boundary method agrees qualitatively with prior kNN 96.22% / 92.38%. These percentages use different operational climate novelty definitions and denominators.

Continuous rarity = log(HDR threshold / KDE density), averaged over 32 splits per introduced cell. This is relative density rarity, not metric distance to an HDR boundary. Regional rank association: same within-20°-block rank centering and whole-block score sign-flip procedure as original kNN (999 random maps plus observed; approximate score-symmetry null).

| Species | Region-centered rho | Raw P | Holm-2 | Leave-one-region range | Cells / blocks |
|---|---:|---:|---:|---:|---:|
| CA | .061582 | .455 | .455 | .038386–.132582 | 857 / 15 |
| CV | .151288 | .005 | .010 | .099066–.185915 | 1126 / 24 |

Full reference rho CA .064706 (P=.478), CV .142913 (P=.015), identical across numerical threshold repeats because subtracting a constant cutoff leaves ranks unchanged. Original kNN 3D rho .062913/.149545, Holm-4 .658/.018 verified. The species difference itself was not tested. These are same-data methodological robustness results, not independent confirmation. All earlier broad null and focused exploratory families remain visible.

## 4. Direct correspondence with the Figure 4 core95 trait hypervolumes

Use the original background-corrected PCA-env outside-native-core group, not the raw Gaussian climate-exterior group above. Original native-versus-novel trait hypervolumes have 1366/30 and 1113/190 native/novel cells. Both numerical procedures return identical membership counts:

| Species | Shared geometric volume (intersection/novel) | Novel-climate actual cells within both native and novel trait HDRs | Outside native but inside novel HDR |
|---|---:|---:|---:|
| CA | 98.31% | 30/30 (100%) | 0/30 (0%) |
| CV | 81.53% | 177/190 (93.16%) | 13/190 (6.84%) |

No observed cell outside both or inside native only in these groups. The 18.47% novel-only geometric volume in CV contains a much smaller fraction (6.84%) of the observed novel-climate cell medians. The denominators are different estimands. The comparison supports broad native phenotypic representation but cannot prove that the 13 cells express historically new traits. Geometric volume may extend into low-density regions; this is not a count of genotypes or mutations. The original 97.5% block-bootstrap geometric sharing intervals and equal-n sensitivities stay unchanged.

## 5. Which measured axes characterize the observed climate-and-trait novelty?

Descriptive profiles use the fixed 32 geographic splits, training-reference SD scaling, separate climate and trait nearest-neighbor reference centroids (five neighbors); no modeled point assigned an artificial environment. For CV:

| Axis | Climate novel/trait familiar: mean native-z | Both novel: mean native-z | Both novel: signed mean neighbor residual |
|---|---:|---:|---:|
| Annual mean temperature | +.969 | +1.392 | +.319 |
| Temperature seasonality | −.634 | −.597 | −.052 |
| Annual rain | +.649 | +.873 | +.336 |
| Rain seasonality | +.763 | +.842 | +.022 |
| Shortwave radiation | +2.106 | +2.065 | +.695 |
| Angle | −.019 | +.924 | +.369 |
| Chroma | +.086 | +1.298 | +.490 |
| Outline | −.104 | +.164 | +.069 |

CV both-novel cell-draws have 57.79% upper-native-angle and 63.06% upper-native-chroma membership. Within that category, squared trait neighbor residual contributions are 27.58% angle, 35.95% chroma and 36.47% outline, so no single trait dominates the joint departure. The familiar category comprises 1065 distinct introduced cells across 34 blocks in at least one split; both-novel 116 cells across 22 blocks at least once (overlap across splits permitted). CA both-novel mean native-z angle +.572, chroma +1.640, outline +1.623; 39 distinct cells across 10 blocks in at least one split. These profiles describe the density-defined groups and are conditional on the selected category, not formal tests that high values cause novelty or that a particular axis explains the geometric set extension. They do not characterize the exact 13 full-reference PCA-core95 cells separately. Do not infer a simple dry climate-high chroma explanation: CV joint-novel groups are not uniformly drier. Regional and trait covariance, photo measurement, and selection on the definition affect all summaries.

## 6. Manuscript bridge and next decision

Proposed Results 3:

"Estimated three-dimensional trait space in novel climatic conditions largely overlapped that of the native range. To link geometric overlap to the actual observations, we evaluated climatic and trait Gaussian density support for the same cells. Among introduced cells outside the reconstructed native raw-climate hypervolume, 96.8% (90/93) of C. arvense and 94.1% (445/473) of C. vulgare remained inside estimated native trait support. Using geographically separated native reference sets yielded corresponding pooled cell-draw proportions of 96.2% and 93.2%. The within-region association of continuous climatic and trait density rarity was weak but positive in C. vulgare (rho=.151, Holm-2 P=.010), and not supported in C. arvense. Among the original PCA-core95 novel-climate cells in the trait hypervolume comparison, all 30 C. arvense and 177 of 190 C. vulgare cells were within estimated native trait support."

Proposed Result 4 opening: identify the phenotype changes underlying the shared/novel pattern, then distinguish climate-matched range breadth from geography-matched novel climate tail-frequency contrasts. The earlier focused extension, including the CV low-chroma Holm-12 P=.0410 and broad 144-test null, is complementary; it does not explain the 13 geometric-boundary cases by itself. Next task: classify actual cell medians in the same original PCA-core95 comparison, use fixed native scale and both R-replay and independently integrated HDR boundaries to describe shared vs novel-only phenotype axes and observed climate; suppress inferential claims for sparse groups. Test climate-associated representation across all three traits using the existing matched-region design, not reselect thresholds or fit scores until significant. Native-transport and water-only reconstruction failures remain in SI. Ecological fitting, plasticity, founder/source differences, and sorting of existing heritable variation remain alternatives; fitness/ancestral/genetic data are missing.

The original V14.3 main text and figure binaries remain unchanged. These are verified aggregate findings on a revision branch; no record-level release or journal submission authorized.

## Core95-specific profile follow-up

[Run 47011524450](https://github.com/zuizui0223/azami/actions/runs/47011524450), commit `e53f8e2e20df49a8ba6e7aef9dcce890dbe7f7a6`, launched on the original core95 classified-cell cohort. The code pins both previously verified Gaussian density-boundary archives by SHA-256, verifies exact group counts, measures agreement at the same actual cells, and summarizes raw and native-SD climate/trait axes, native tail mass and nearest-reference residuals. Descriptive group profiles require at least 10 cells and 3 geographical blocks. A location-only shared-vs-novel-only pairing within the existing 20-degree blocks provides an additional descriptive contrast if at least five pairs and three blocks remain. These analyses condition on group membership, not causal effects or independent tests of trait differences. No further significance family or model/threshold selection. No individual IDs, locations or traits are exported. [Code](../../analysis/v5/v143_core95_boundary_profile.py). Results not yet verified at launch.
