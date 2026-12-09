# V14.3 supervisor follow-up — 2026-12-03

The V14.3 manuscript and all V13.2 frozen results remain unchanged. This is a targeted post-result response to four supervisor questions, not independent preregistered confirmation. New analyses must retain negative results, cohort losses, and source differences.

## 1. Annual precipitation versus precipitation in the observation month

- The original Part I cohort contains 157,822 screened native records / 242 source-assigned taxon names. Reproduce the original five-axis all-cell within-taxon-pair-centred coefficients and pointwise intervals at 1° and 5° before evaluating alternatives. The exact full-cohort gate is 63/31 taxa and 7,117/814 cells; 153,843/132,998 observations contributing to the eligible cells.
- The earlier [seasonal analysis](../../analysis/v5/results/climate_directions/RESULTS_JA.md) used another model: 178 taxa / 1,209 5° cells for angle. Observation-month rain had between/within beta +0.111667 [−0.026243, 0.249578] / +0.145712 [−0.116329, 0.407753]. Warm-quarter rain had +0.112386 [0.006413, 0.218360] / +0.214438 [−0.147902, 0.576778]. These are not direct comparisons with the present signed-pair coefficients. The observation month fell in the local warmest quarter for only 60.5% of the earlier angle-eligible records.
- New [monthly rainfall code](../../analysis/v5/v143_supervisor_monthly_rain.py): recover original native records using authenticated sources, attach WorldClim v2.1 monthly precipitation normals (1970–2000, 10 arc-min, exact previously verified archive hash), retain complete common support and original cell eligibility. Compare original CHELSA annual rain, WorldClim annual sum, observation-month rain, observation-month plus preceding-month sum. Keep the other four CHELSA predictors, common cell and taxon sets, annual-climate analogue pair selection and 24 fixed rarefactions identical within the comparison. Report all traits and coefficients, common-support cohort losses, paired taxon-bootstrap intervals for total and precipitation partial R² contrasts. These are within-sample descriptive fit comparisons, not geographical holdout prediction or experimental proof. The WorldClim annual control is essential because products, normal periods and spatial resolutions differ. An observation date is a proxy for flowering month, not a verified phenological window; a monthly normal is not rain on the photography date.
- Mechanism diagnostic: add dry-quarter precipitation or observation-month plus preceding-month rain to the fixed WorldClim annual model and report change in the BIO15–chroma coefficient. This is a conditional association check, not causal mediation or a direct test of drought physiology. No substitution of the manuscript's annual result until completed and reviewed.

## 2. Biological interpretation of water-related colour and orientation

BIO15 is the coefficient of variation of monthly precipitation, not mean dryness, actual plant water deficit or flowering-stage stress. Seasonal drought can occur even in high annual rainfall. Potential mechanisms include environment-dependent reproductive performance of pigmented plants, pigment plasticity, flowering phenology, pollinators and source/taxon structure. The evidence does not establish a pigment mechanism for photographic chroma.

**Suggested Discussion text, pending the new analyses:**

Annual precipitation and precipitation seasonality may correspond to different functional demands on floral presentation. In the asteraceous species *Cremanthodium campanulatum*, wetting reduced pollen viability and experimentally erect capitula produced fewer achenes than naturally nodding capitula (Chen et al., 2013; https://doi.org/10.1080/17550874.2012.702793). Rain avoidance may therefore be a plausible explanation for the geographic association with photographed orientation, although pollination trade-offs and actual gravitational orientation were not measured here. Variation in the seasonal distribution of rainfall may instead expose plants to periodic water limitation. In drought and well-watered treatments across five polymorphic species, including *Cirsium palustre*, the relative reproductive performance of pigmented and white-flowered morphs depended on watering conditions (Warren & Mackenzie, 2001; https://doi.org/10.1046/j.1469-8137.2001.00159.x). Associations between aridity and floral anthocyanin morph frequencies have also been observed across North American species (Sullivan & Koski, 2021; https://doi.org/10.1098/rspb.2020.2693). These studies motivate a water-stress hypothesis, but they do not establish that a higher photographic chroma value reflects more anthocyanin, that seasonal precipitation variation necessarily increases stress during flowering, or that the observed association is genetic. Direct physiological measurements, flowering-stage water balance, phenological data and common-garden manipulations would distinguish competing explanations. Floral presentation can also involve trade-offs between rain protection and pollen transfer (Yu et al., 2021; https://doi.org/10.1111/plb.13197).

Do not claim "seasonality causes greater anthocyanin production" or "drought drives invasion" from the present analysis. The published *C. palustre* Table 2 means (50 plants per morph per watering condition) are pigmented/white estimated seed number 488/259 under drought and 1078/1262 when watered. The reported morph-by-treatment effect was tested across all five species, with species-dependent response. Stem pigmentation and flower morph are distinct from continuous floral C*. The current Part II water-occupancy and direction tests did not establish that BIO15 or annual rain explains the new-climate enrichment curves ([prior water occupancy](../../analysis/v5/results/phenotype_water_occupancy/RESULTS_JA.md); [curve reconstruction](../../analysis/v5/results/phenotype_water_curve_reconstruction/RESULTS_JA.md)).

## 3. Clarify the actual paired-cell examples

For the photo-linked example panels, replace the standalone label **Actual paired cells** with **Illustrative observed taxon–cell pair**; use **Cell A** and **Cell B** in each panel, and identify panel (a) as precipitation/orientation and panel (b) as precipitation seasonality/chroma. Original poster notes and the archived [figure legend](V13_1_SUPPORTING_FIGURE_LEGENDS.md) identify:
- Rain/angle: former R-A = *C. hookerianum*, former R-B = *C. erisithales*.
- Seasonality/chroma: former C-A = *C. oligophyllum*, former C-B = *C. ciliatum*.

**Replacement caption text:** The outlined point identifies one selected comparison between two observed taxon-by-geographic cells. Each cell contains observations assigned to one taxon within a 1° grid cell; the models use cell-level median values. The plotted climate and trait differences are centred within taxon pairs and adjusted for the other four climatic variables. Each photograph illustrates one head from a constituent cell, not its cell median or an independently selected statistical test. The A/B labels are local example labels, not treatment classes or native/introduced range categories. Photos were chosen for readability and licensing, not randomly. Preserve exact original attribution and link credits from the archived legend.

These are manuscript-ready caption and label instructions, not a claim that the Word/PPTX binary has been edited.

## 4. C. vulgare orientation: geometry versus probability distributions

The Gaussian hypervolume plots show estimated sets from standardized three-dimensional cell medians; generated set-operation points are not observed probabilities. Analyze actual angle distributions directly. The fixed full-cohort 1° groups are native 1,113 cells, introduced 1,139, introduced analogous 931, introduced novel 190; mixed ties are retained only in the full introduced range. Primary analysis: each cell median has one vote. Sensitivity: equal total weight per cell across its complete eligible observations. Fixed native q20/q80 define outer tails; output mean, SD, central 80% width, two tail fractions, and full empirical CDF sampled at 1-degree increments. No trait outcome used for matching.

For inference, use the existing 338 climate-matched native/introduced pairs (13/20 endpoint blocks), and the existing 146 within-introduced geographically matched analogous/novel pairs (14 blocks). Compare mean, SD, combined outer-tail mass, and maximum absolute CDF gap; Holm across eight tests within each unit representation and all 16 jointly. The across-range null uses a centered joint-geographic-endpoint bootstrap approximation, not an exact randomization; the within-introduced null uses whole-region label sign reversals. Percentile intervals for maximum CDF gap are descriptive (nonnegative), not significance tests. No restriction to the hypervolume intersection or to native phenotype support; do not interpret differences as selection or evolved change. The no-truncation scope differs from the earlier conditional curves. Code: [angle distribution follow-up](../../analysis/v5/v143_supervisor_angle.py).

Prior continuous conditional curvature: +0.175251 for novel versus analogous angle, Holm-24 P=0.07299805; neither this nor hypervolume geometry alone establishes different marginal distributions. The new explicit distributional comparison is intended to resolve that question under the existing sampling/matching assumptions.

## 5. Verified follow-up results (2026-12-03)

[Run 46993329186](https://github.com/zuizui0223/azami/actions/runs/46993329186), commit `22baf85ddb56c679bafb7cad24b016b2e9db485b`: both jobs completed successfully. Downloaded aggregate ZIPs matched GitHub SHA-256 and passed ZIP CRC checks. No raw inputs retrieved into this conversation. Source-level re-estimation occurred in the authenticated runner. The original V14.3 claims and numerical inputs have not been changed.

### Part I: identical analysis units; no consistent gain from using observation-month rain

Artifact 15665067887, SHA-256 `f13ff8e978671c9b44040d668d09fd9ebd318fc5017d4731cc8cf375b7f70728`, 17,552 bytes. 222 coefficient rows, 52 fit-contrast rows. Full-cohort 30 coefficients and pointwise intervals exactly reproduced within the fixed numerical tolerance before evaluating alternatives. WorldClim monthly support: 157,821 of 157,822 records; all 242 taxa, all originally eligible taxon-cell units, all 24 draws and annual-based taxon pair draws retained (2,582/1,380 taxon-pair-by-rarefaction units). 1°: 153,842 contributing records; 5°: 132,997.

| Fixed common-cohort rainfall predictor | Angle beta at 1° [pointwise 95%] | Angle beta at 5° [pointwise 95%] | Rain partial R² 1° / 5° |
| --- | --- | --- | --- |
| CHELSA annual | .117080 [.015474,.220216] | .182875 [.021658,.339272] | .004917 / .010666 |
| WorldClim annual sum | .077454 [−.062231,.217650] | .102136 [.001673,.309955] | .001710 / .003094 |
| WorldClim observation month | .070890 [−.084616,.227587] | .121468 [−.048848,.294779] | .001694 / .008351 |
| WorldClim observation + preceding month | .074013 [−.080762,.234611] | .159577 [.001812,.341413] | .001687 / .012433 |

At 1°, both monthly alternatives have nearly identical partial R² to WorldClim annual rain (differences −.000016 and −.000023). At 5°, the corresponding differences are +.005257 [−.019280,.045768] and +.009338 [−.013348,.044895]. Against CHELSA annual, the 5° two-month difference is +.001767 [−.018780,.028725]. All paired partial-R² and total-R² contrast intervals for angle include zero. The comparison is conditional on common support and fixed annual climate-based pair selection; model fit is not spatially held-out predictive performance. Annual versus monthly predictors are not interchangeable and cross-product contrasts are subject to different normal periods/resolution. Do not interpret non-support as equivalence. **Retain annual CHELSA as the manuscript main analysis; report the full monthly sensitivity.**

### Part I: seasonal precipitation and chroma

| Common-cohort model | BIO15 beta 1° [pointwise 95%] | BIO15 beta 5° [pointwise 95%] |
| --- | --- | --- |
| WorldClim annual + original four other CHELSA axes | .204881 [.065776,.345772] | .228456 [.037590,.375864] |
| Also adjust observation + preceding month rain | .204970 [.064797,.350144] | .214057 [.026443,.353655] |
| Also adjust driest-quarter rain | .239127 [.021097,.427867] | .248984 [−.209773,.449389] |

Adding the two-month measure changes BIO15 beta by +.000090 [−.024772,.021362] at 1° and −.014398 [−.060867,.009697] at 5°. Adding dry-quarter rain changes beta by +.034247 [−.074404,.123274] and +.020528 [−.297156,.099663], respectively. No supported attenuation. The direct dry-quarter chroma coefficients are +.066378 [−.128688,.249227] / +.043814 [−.463598,.277564]. A two-month rain term is near zero at 1° but positive at 5° (+.142304 [.032897,.287041] in the joint annual model), not a consistent simple dry-month/high-chroma relationship. All pointwise post-result exploratory intervals; neither causal mediation nor proof of absence of drought effects. The seasonality association is not reducible to the tested precipitation proxies. Actual water balance, VPD, phenology and pigmentation remain unmeasured; do not claim a demonstrated drought mechanism.

### Part II: observed orientation distributions (C. vulgare)

Artifact 15666216469, SHA-256 `89da3c94dba4537839acdc4317472f466094304d56f15328df7214165d0251f9`, 18,185 bytes. 8 summary rows, 1,448 CDF rows, 16 tests. Verified CDF monotonicity, terminal probability one, exact mean/SD/tail differences, sum of both tail fractions, and both Holm families independently. Original cell counts, focal climate overlap and matching gates passed.

| Group | 1° cells | Median angle (cell medians) | SD across cell medians | Central 80% width | Outer native quintile mass |
| --- | ---: | ---: | ---: | ---: | ---: |
| Native | 1,113 | 62.44° | 26.09° | 62.14° | 39.98% |
| Introduced all | 1,139 | 62.39° | 25.17° | 58.44° | 35.12% |
| Introduced analogous | 931 | 62.20° | 24.43° | 55.97° | 33.51% |
| Introduced novel | 190 | 63.14° | 28.93° | 67.30° | 42.63% |

The outer tail cutpoints for cell medians are 42.364° and 81.121° from the contemporary native sample. New-climate cells show broader observed distribution, not a large median shift. These full-group summaries are descriptive.

| Comparison / representation | SD reference → comparison | Difference [pointwise 95%] | Raw P | Holm-8 within representation | Holm-16 overall |
| --- | --- | --- | ---: | ---: | ---: |
| Native → introduced, 338 climate-matched pairs; cell medians | 25.872 → 24.051° | −1.821 [−9.558,6.916] | .690250 | 1 | 1 |
| Same, equal-cell observation weights | 38.633 → 39.858° | +1.225 [−4.010,6.031] | .619500 | 1 | 1 |
| Analogous → novel, 146 geographic pairs; cell medians | 23.909 → 29.009° | +5.100 [1.304,11.779] | .011108 | .088867 | .166626 |
| Same, equal-cell observation weights | 37.389 → 41.284° | +3.895 [2.162,7.785] | .003418 | .027344 | .054688 |

At the cell-median scale, geographically matched novel cells have +21.3% angle SD, while the equal-cell observation analysis has +10.4%. The primary cell-median analysis does not survive Holm-8; the observation-weighted sensitivity passes its own family but not Holm-16 across both representations. Matched mean differences (cell median / observation) are +1.980° / +2.428° across ranges and +2.511° / +2.412° within introduced climate groups; all adjusted P=1. The outer-tail mass increases by 8.22 pp / 7.53 pp within introduced matched comparisons (Holm-8 1 / .086304; Holm-16 1 / .172607). All four omnibus CDF-gap tests adjusted P=1. Therefore **angle variability broadening is a plausible exploratory pattern in novel climates, not confirmed by the overall family and not evidence of a general native–introduced orientation shift or a distinct mode of selection.** The high-angle set extension in the Gaussian hypervolume is compatible with this marginal pattern, not a density estimate.

Suggested Results sentence: "In *C. vulgare*, the full native and introduced distributions of cell-median angle had similar medians (62.44° and 62.39°). Within the introduced range, geographically matched novel-climate cells had higher angle standard deviations than analogous-climate cells (29.01° versus 23.91°; unadjusted P=0.0111, Holm-8 P=0.0889). The increase was directionally consistent when observations were weighted equally by cell, but neither representation passed correction across the full 16-test family."

## Revision disposition

- Add the matched-support monthly rainfall sensitivity to Supporting Information, retain the V14.3 annual main result.
- Add the seasonal water-stress discussion as a competing hypothesis, explicitly state non-support for the tested precipitation-only attenuation.
- Adopt the paired-cell caption/label instructions above; actual Word/PPTX binary not yet changed.
- Add the observed orientation distribution to Supporting Information, with the full tests (including null results), rather than converting the exploratory SD contrast to a new main finding.
- The original manuscript and public-data approval remain unchanged. New analyses are post-feedback exploratory extensions, not independent confirmations. Keep both output ZIPs and receipts; GitHub Actions artifacts are time-limited. No record-level data or manuscript binary released.

## Unified distribution follow-up — completed

The symmetric two-species, three-trait, two-contrast analysis succeeded in [run 46998432010](https://github.com/zuizui0223/azami/actions/runs/46998432010), after correcting only numerical tolerance in the initial synthetic check. All 144 tests were estimated; none passed Holm correction in either 72-test representation or the joint family. The previous four targeted chroma point estimates and two raw permutation probabilities were reproduced. For interpretation of the new Part II results, use the [verified unified distribution report](PART2_UNIFIED_DISTRIBUTION_RESULTS_20261203.md). Keep the original focused-test history and full output; do not treat the broad null result as equivalence or revert to a narrower correction family to claim a new discovery. Current main manuscript is unchanged.
