# Azami | Global photographic phenotyping of thistles

> **2026-12-25 outline audit:** V49 is not submission-ready. An axis-rotation defect and foreground masking issues were confirmed. [Diagnostic checkpoint and two-trait KDE revision](manuscripts/integrated_v4_20261218/GEB_v50_audit/README.md). Historical manuscript and estimates are preserved pending correction.

> **Latest working manuscript: GEB v49 (2026-12-25; five figures: photographic pipeline and KDE overlap)** — *Flower-head diversity in thistles from large-scale photographs: across species and after introduction*. Not submitted or published.
>
> [v49 package](manuscripts/integrated_v4_20261218/GEB_v49/README.md) · [Main PDF](manuscripts/integrated_v4_20261218/GEB_v49/Cirsium_GEB_v49_Main.pdf) · [SI PDF](manuscripts/integrated_v4_20261218/GEB_v49/Cirsium_GEB_v49_Supporting.pdf) · [v28 main-branch archive](manuscripts/integrated_v4_20261218/GEB_v28/README.md)

## Current findings (GEB v49)

| Result | Main finding |
| --- | --- |
| Method and geography (Figs. 1–2) | 157,822 native observations, 242 taxa; direct continuous photographic phenotyping. Fig. 1 traces an actual archived YOLO detection from raw photo to head crop and numerical traits, plus four high-resolution production-extraction illustrations; Fig. 2 shows native sampling scope and species-specific native/introduced maps. Botanical comparisons, measurement checks and observed within-taxon variance are documented in Appendix S1. |
| R1 | Adjusted floral overlap increases 4.7 percentage points across a 0.9 climatic affinity contrast; the relationship also persists across 13,635 North America–Old World taxon pairs (Results and Appendix S3). Fig. 3 shows the full-cohort distribution and adjusted overlap contrast; the ≥40-observation subset is a sensitivity check in Appendix S3. |
| R2 | Three focal regional gradients: rainfall–angle, radiation–angle (opposite directions), and rainfall seasonality–chroma. Figure 4 shows all 15 primary 1° coefficients with pointwise 95% intervals; pooled gradients vary among taxa. Only chroma survives the full 15-combination Holm sensitivity. |
| R3 | 161,089 observations of two species: floral overlaps 0.955 and 0.938 versus annual climate overlap 0.084 and 0.109. Floral overlaps fall within native geographical holdout ranges. Flowers beyond the native climatic core cover 88.0% and 92.6% of native floral volume. |

Photographic phenotyping enables the central ecological findings (R1 convergence-consistent resemblance and R2 three functionally interpretable gradients); R3 uses introductions as a cross-continental natural experiment asking whether climatic novelty entails floral novelty while holding species identity fixed. Five figures. Fig. 5 overlays actual marginal KDE regions and shared density with separate 2D and full-space overlap annotations; native geographic holdouts are reported in the Results and SI. Conditional climate breadth and geographic transfer are archived in v36 rather than the submission SI. See the [v49 evidence and revision notes](manuscripts/integrated_v4_20261218/GEB_v49/README.md). Estimates and ecological results are unchanged from [v46](manuscripts/integrated_v4_20261218/GEB_v46/README.md), [v45](manuscripts/integrated_v4_20261218/GEB_v45/README.md) and [v44](manuscripts/integrated_v4_20261218/GEB_v44/README.md); R1 and R3 figures are redrawn from the adopted estimates; R2 and geography figures are unchanged. SI content is byte-identical to v45; the numerical baseline is [v42](manuscripts/integrated_v4_20261218/GEB_v42/README.md) and [v41](manuscripts/integrated_v4_20261218/GEB_v41/README.md). The two archived sensitivity and variation summaries remain in SI. Historical materials below are retained for reproducibility.

<details>
<summary>Historical V14.3 manuscript, results and repository documentation (superseded where v24 differs)</summary>

## Historical baseline — V14.3

> **Previous working paper — V14.3 (2026-12-02)**  
> *Global photographic phenotyping reveals climate-associated structure and redistribution of floral variation in thistles*. A Research Article candidate for **Global Ecology and Biogeography (GEB)**, not submitted or published. V14.3 retains **two parts and four main-text results**, with R1 and R2 adopted on 9 December 2026 and R3/R4 unchanged. The analysis and result crosswalk were merged into `main` in [PR #175](https://github.com/zuizui0223/azami/pull/175). The author working Word manuscript and integrated SI are maintained outside this public repository.
>
> **旧版：V14.3。** 在来域の気候と花形質の対応（Part I）から、新規気候への進出に伴う形質空間の共有・表現型頻度の再配分（Part II）へ。主結果1は種内変異の優占（70.5%）と種間の弱い気候–形質分布対応、種内地域間の対応は未確証。主結果2は降水量・日射量と頭花の向きの対照的な地域対応、および降水季節性と彩度の対応です（2026-12-09確定、探索的関連）。旧V4の3結果構成は現在の原稿ではありません。

## Start here

| Purpose | Current entry point |
| --- | --- |
| **V14.3 results, figures, cohorts and interpretation** | [Current result crosswalk and evidence](manuscripts/v5_two_part_20261126/V14_3_RESULT_CROSSWALK_20261202.md) |
| **Adopted R1 (9 December)** | [Methods, Results, Discussion and Figure 2](manuscripts/r1_adopted_20261209/README.md) · [Workflow lock](analysis/v5/R1_ADOPTED_WORKFLOW_LOCK_20261209_JA.md) |
| **Adopted R2 (9 December)** | [Methods, Results, Discussion and all 30 estimates](manuscripts/v5_two_part_20261126/V143_R2_COMPACT_METHODS_RESULTS.md) · [Final analysis specification](analysis/v5/V143_R2_FINAL_WORKFLOW_LOCK_20261209_JA.md) · [Figure 3](manuscripts/v5_two_part_20261126/figures/Figure_3_adopted_R2.svg) |
| Numerical methods and supporting evidence | [Integrated scientific SI (V13.2)](manuscripts/v5_two_part_20261126/V13_2_SUPPORTING_INFORMATION.md) · [updated figure legends (V13.1)](manuscripts/v5_two_part_20261126/V13_1_SUPPORTING_FIGURE_LEGENDS.md) |
| Manuscript versions and submission gates | [Manuscript guide](manuscripts/README.md) · [submission preflight, 1 December](manuscripts/v5_two_part_20261126/GEB_SUBMISSION_PREFLIGHT_20261201.md) |
| Analysis and reproducibility | [Analysis guide](analysis/README.md) · [verified replay run](https://github.com/zuizui0223/azami/actions/runs/46831457051) · [archive repair and verification](https://github.com/zuizui0223/azami/actions/runs/46834832283) |
| Historical analyses | [V4 article (October version)](manuscripts/v4_s1_s2_frozen_20261025/GEB_RESEARCH_ARTICLE.md) · [legacy archive](legacy/README.md) |

The scientific SI is the repository's numerical reference, not the latest formatted V14.3 submission SI. The crosswalk controls current interpretation when earlier prose or uncertainty estimates differ.

## Four main results

### Part I — Within- and among-taxon variation across native ranges

**Result 1 | Within-taxon variation predominates, with weak climatic correspondence among whole-range phenotypic distributions (Figure 2; adopted 9 December 2026).** Across 157,822 observations and 242 taxa, 70.5% [66.6%, 74.2%] of standardized observed trait variance occurs within taxa (equal taxon weighting). Across 29,161 whole-range taxon pairs, climate affinity is weakly positively associated with trait density overlap after accounting for record counts, geographic distance and specified spatial and taxonomic dependence (β = 0.0372 [0.0197, 0.0546]; covariance-refitted block-deletion sensitivity interval). The common regional association within 78 taxa and 103,962 regional pairs is unresolved (β = 0.0225 [−0.0727, 0.1178]; conditional second-stage refits). These estimands have distinct spatial supports and standardizations. Neither a hierarchy effect difference nor historical convergence is established. Outline omission preserves the qualitative full-cohort pattern; restriction to ≥40 observations gives a similar among-taxon estimate but wider uncertainty. Global molecular phylogeny remains incomplete. [Adopted R1 text and Figure 2](manuscripts/r1_adopted_20261209/README.md) · [Supplement](manuscripts/r1_adopted_20261209/R1_SUPPLEMENT.md). Earlier 1°/5° median-distance results remain supplementary evidence.

**Result 2 | Contrasting climatic associations of capitulum orientation and chroma (Figure 3; adopted 9 December 2026).** The same regional estimator uses 1° as the primary support and 5° as a coarse-support sensitivity. All five climate predictors enter the model simultaneously.

| Climate dimension → trait | 1° standardized coefficient [conditional pointwise 95% interval] | 5° standardized coefficient [conditional pointwise 95% interval] |
| --- | ---: | ---: |
| Annual precipitation → more downward image-referenced head angle | +0.117 [0.005, 0.229] | +0.183 [0.001, 0.365] |
| Mean shortwave radiation → more upward image-referenced head angle | −0.190 [−0.343, −0.037] | −0.045 [−0.266, 0.175] |
| Precipitation seasonality (BIO15) → greater photographed chroma | +0.206 [0.090, 0.322] | +0.226 [0.063, 0.389] |

The radiation–angle interval excludes zero only at 1°. None of the historical 30 tests survived Holm correction; rain–angle is sensitive to geographic-block resampling. These are exploratory regional associations. Protection–presentation is a literature-grounded hypothesis, not a demonstrated fitness trade-off. See [adopted R2 manuscript text](manuscripts/v5_two_part_20261126/V143_R2_COMPACT_METHODS_RESULTS.md) and [all 30 frozen regional coefficients and intervals](analysis/v5/results/v143_regional_covariance_sensitivity/r2_regional_intervals_log_precision.csv). Original [bootstrap coefficients and intervals](analysis/v5/results/native_seasonality/v5_signed_pairs_seasonal.csv) are retained. The two supports differ in eligible taxa and are not independent replicates. Image-plane angle and chroma are photographic proxies.

[Part I results and sensitivity analyses](analysis/v5/results/native_seasonality/RESULTS_JA.md)

### Part II — Within-species comparisons of native and introduced ranges

**Result 3 | Climatic occupancy differs across ranges while novel-climate trait space is largely shared (Figure 4).**

| Metric | *Cirsium arvense* | *Cirsium vulgare* |
| --- | ---: | ---: |
| Introduced climatic occupancy mass outside the native 95% core | 18.8% | 44.0% |
| Raw occupied five-dimensional climate volume (introduced/native), 97.5% block-bootstrap interval | 0.912 [0.494, 1.708] | 2.158 [1.073, 3.466] |
| Novel-climate three-trait volume shared with the native reference, 97.5% block-bootstrap interval | 98.3% [93.4%, 99.1%] | 81.5% [73.1%, 92.0%] |

Both species exceed the operational majority-sharing criterion. Only the *C. vulgare* raw occupied climate-volume interval excludes one, with a lower bound close to one. Raw climate volume, background-corrected occupancy mass and trait-volume sharing have distinct denominators; they are not interchangeable. No direct species contrast, fundamental-niche change, trait-space equivalence or adaptive genetic change is demonstrated.

**Result 4 | Chroma distributions are redistributed across ranges and introduced climatic contexts (Figure 5).**

| Contrast | *C. arvense* | *C. vulgare* |
| --- | ---: | ---: |
| Central 80% chroma width difference, introduced minus native (climate-matched cells), 97.5% interval | +1.747 C* [−4.750, 4.934] | +4.993 C* [0.115, 10.981] |
| Lowest native chroma quintile: analogous → novel climates (geographically matched introduced cells) | 18.44% → 11.35% | 20.26% → 10.87% |
| Holm-adjusted P for lowest-quintile difference | 0.0234 | 0.00684 |

The width increase in *C. vulgare* (+14.47%) has marginal interval support; the low-chroma reduction is supported in both species in the specified comparisons. These follow-up endpoints are exploratory and use the existing records. For the conditional curves, the historical cross-range curvature P = 0.00284 is superseded by the regional endpoint-deletion inference (Holm P = 0.748). The *C. vulgare* within-introduced curvature remains supported only under the primary novelty definition (Holm P = 0.0264). These are relative photographic phenotype frequencies, not fitness curves or selection gradients.

[Current Part II inference](manuscripts/v5_two_part_20261126/CURRENT_INTEGRATION_STATUS_20261201.md) · [direct marginal results](manuscripts/v5_two_part_20261126/part2_direct_marginal_20261201.csv) · [Gaussian trait intervals](manuscripts/v5_two_part_20261126/part2_direct_trait_hypervolume_intervals_20261201.csv)

## Data scale and analysis units

| Cohort | Records / taxa / cells |
| --- | --- |
| Full archived metadata source (not an analysis denominator) | 665,115 observations; 1,122,854 photo records |
| Part I screened native source | 157,822 records; 242 taxon names |
| R1 whole-range comparison | 242 taxa; 29,161 non-independent pairs |
| R1 within-taxon regional comparison | 78 taxa; 103,962 non-independent regional pairs |
| R2 1° eligible | 153,843 records; 63 taxa; 7,117 taxon–cell units |
| R2 5° eligible | 132,998 records; 31 taxa; 814 taxon–cell units |
| Part II focal species, climate cohort | 144,178 records after observer–cell deduplication |
| Part II complete three-trait cohort | 79,421 records (two species) |

The cohorts overlap. Do not add these counts or equate photos, observations, detected heads and cell summaries. Reported observation years: 1899–2026, median 2023 (5th–95th percentiles 2018–2026); historical capture dates have not been independently authenticated. CHELSA climate normals: 1981–2010. [Observation-year audit](manuscripts/v5_two_part_20261126/SUBMISSION_OBSERVATION_YEAR_RESULTS_20261201.md).

## Scientific contribution and limits

Continuous photographic phenotyping retains distributions of multiple traits rather than reducing each taxon to one mean. Native climate-associated structure motivates comparisons of phenotype-space extent and representation in introduced climates. Extensive trait-space overlap and changed chroma frequencies suggest that existing phenotypic diversity may provide options in unfamiliar environments. They cannot distinguish ecological fitting, plasticity, source-population differences or natural selection on standing genetic variation.

Image-referenced angle is not gravity-referenced posture; photographic C* is not calibrated reflectance or pigment concentration; projected outline depends on viewing conditions. Tissue/mask contamination and measurement-selection bias remain limitations. Successful numerical replay is not independent biological measurement validation. No specific adaptive mechanism, selection regime, or trait evolution is demonstrated.

## Reproducibility and submission status — 2026-12-02

| Gate | Status |
| --- | --- |
| Scientific result lock and V14.3 structure | R1/R2 adopted 9 December; R3/R4 unchanged; [main result crosswalk](manuscripts/v5_two_part_20261126/V14_3_RESULT_CROSSWALK_20261202.md) |
| Part I processed-input replay | Historical seven tables / 240 rows verified; adopted R1 source runs in [R1 lock](analysis/v5/R1_ADOPTED_WORKFLOW_LOCK_20261209_JA.md) |
| Part II processed-input replay | Successful: four direct marginal endpoints, four primary Gaussian hypervolume point-estimate comparisons, conditional curves |
| Hypervolume interval audit | Four original 199-draw block bootstrap comparisons archived; 796 draws checked separately, not newly refitted by the primary replay |
| Author-only processed-data archive | Verified: four encrypted bundles and one receipt saved in an unpublished GitHub draft; all five remote assets matched |
| Source licence census | Completed: historical metadata; 138,247 of 665,115 observation licences and 236,681 of 1,122,854 photo licences missing/unspecified |
| Public redistribution rights, anonymous reviewer access and stable publication archive | Pending |
| Final author declarations, submission package and approval | Pending; not submitted |

[Four successful replay jobs](https://github.com/zuizui0223/azami/actions/runs/46831457051) · [successful archive repair](https://github.com/zuizui0223/azami/actions/runs/46834832283) · [licence census](https://github.com/zuizui0223/azami/actions/runs/46814429537). The original storage failure is retained for provenance. Author-only storage is not a public deposit or a third-party reproducibility demonstration. Key custody, independent access, licensing and durable reviewer access are separate gates.

## Repository and access boundaries

- [`manuscripts/`](manuscripts/README.md): result crosswalk, numerical evidence, historical manuscript text and submission documentation. The current V14.3 Word and formatted SI binaries remain outside public Git.
- [`analysis/`](analysis/README.md): V5 scripts and frozen outputs, V14.3 replay/archival code; V4 and earlier scientific histories retained separately.
- [`legacy/`](legacy/README.md), [`tests/`](tests/), [`.github/workflows/`](.github/workflows/): archived analyses, verification and protected-data workflows. Preserve original correction families, sample definitions, null results and run records.

Original software remains MIT ([LICENSE](LICENSE)); prior CC BY 4.0 approval concerns only author-controlled, legally redistributable aggregate outputs, not all original photographs, observations, or row-level processed data. See [NOTICE](NOTICE.md) and the [V14.3 rights checkpoint](manuscripts/v5_two_part_20261126/V14_3_RESULT_CROSSWALK_20261202.md). A historical licence string is not a current authorization. No V14.3 public-data DOI or anonymous reviewer access link is established. Do not publish an unpublished draft, disclose encryption keys, release restricted material or submit the paper without author approval.

**Historical versions:** the [October V4 scope lock and 3-result article](manuscripts/v4_s1_s2_frozen_20261025/GEB_RESEARCH_ARTICLE.md), [V4 analysis](analysis/v4/README.md), [V4 deposit candidate](docs/ZENODO_V4_RELEASE_HANDOFF.md), and [historical repository map](docs/REPOSITORY_MAP.md) remain available for provenance. They are not the current article structure or a substitute for V14.3 evidence. Keep scientific results stable and record any new verification or revised interpretation through reviewable changes.

</details>
