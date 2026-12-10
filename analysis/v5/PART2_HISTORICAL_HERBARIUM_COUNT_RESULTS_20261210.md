# Historical herbarium specimen support — verified eight-country counts (2026-12-10 JST)

## Source and execution
Fixed design ccd38042, implementation bfe2e627. Initial run 48485067533 stopped before API access at a synthetic exact-float comparison of analytic rarefaction to 30. Corrected to absolute tolerance 1e-10 in e7bd1252, no estimator or support changes. Replacement run 48485158216 produced eight country artifacts. All actual ZIPs were downloaded and independently checked in local Python (64 CRCs pass, SHA256 matched API). Read 576 period-count, 10800 annual-count, 288 effort-proxy rows; unique keys, exact within- and across-period count reconstruction for all 48 taxon/scope country combinations, georeferenced<=all in every period, ratio and denominator gates replayed. All year-facet sums exactly equal query counts (1800–2024). Geometry failed on nonempty sources; do not infer success from the job conclusion.

| Country | Original count artifact | SHA256 |
|---|---:|---|
| US |16372765934|32deee545213c63fffd07c9ad763453a1e7de11e0b452484ae19510ef321a1c4|
| CA |16371812643|6be7d206054b849c8536f8db817bc442355131312efb4234c6e22c5c23014059|
| AU |16373110060|d5769383f775f352538df12c8b1512dc9055b9cd8abb2fe37bdb6cf6ec41bbea|
| NZ |16373005801|80aa3a6823198edd13045ef13452f4afa46c9c9c586f56a4e613c32cf1b0106d|
| ZA |16372760980|f938f74f621377f8fb2ae5f769cdc30ce05e148374edc0cad5eb6af1c0e79119|
| CL |16371876802|20ed4e84c83a58a5e8262be21cdbc73b15d38dc70aa4dfb9e52917beb5a90c03|
| GB |16373030759|7e457db907f4f7078955d0ebd28de7fc5e9aeb7cc3d000e2afacfb033eb39d40|
| DE |16372556439|c8b678f0d850bb216f07005cb8dadf08bca3f1fd1c60311141d614259374726f|

Current GBIF public occurrence search GET snapshot, explicit legacy Backbone checklist d7dddbf4-2cf0-4f39-9b2a-bb099caae36c. Exact accepted name match CA3113414, CV3112801, Asteraceae3065. This is a different taxonomy from the original frozen WCVP authority. GBIF June 2026 migration note https://data-blog.gbif.org/post/catalogue-of-life-taxonomic-backbone/ describes distinct COL XR and Backbone scopes. No new current COL counts claimed. For publication request formal DOI download with fixed predicates; count ZIP and queries establish current API provenance, not a permanently frozen record census.

## Verified support (1800–2024)
| Country | CA all / geo | CV all / geo | Earliest reported CA / CV year in window |
|---|---:|---:|---|
| US |6039/3799|6034/3696|1822/1838|
| CA |1082/702|605/371|1821/1821|
| AU |102/98|1037/991|1882/1854|
| NZ |165/138|257/225|1880/1873|
| ZA |8/2|256/220|1917/1898|
| CL |0/0|19/13|unavailable/1905|
| GB |374/201|188/121|1814/1819|
| DE |660/459|276/194|1817/1838|

17102 focal source records total, 11230 georeferenced/no flagged geospatial issue search results, BEFORE coordinate uncertainty screen, approximate collection-event thinning, or row-predicate replay. GB CA has two additional pre-1800 results; these and all 2025/26 counts retained separately. Earliest reported year is not an authenticated specimen date or first arrival. No taxon absence inferred from zero search records. Country scopes include all GBIF country-coded occurrences; US differs from former mainland-only union. Countries not independent introductions. GB/DE are native-range context, not verified nonexpanding controls.

## Descriptive collecting-composition example
All focal PRESERVED_SPECIMEN counts divided by all Asteraceae counts in the same country and period, per 1000. This is a target-group temporal proxy only. It can differ from absolute count trajectories and does not adjust for spatial effort, changing taxon interest, species misidentification or mobilization of museum collections.
| Australia window | CA /1000 | CV /1000 |
|---|---:|---:|
| 1875–1899 |.669531|.390560|
| 1900–1924 |.524521|2.202990|
| 1925–1949 |.482901|1.887703|
| 1950–1974 |.246173|1.770098|
| 1975–1999 |.235289|2.524010|
| 2000–2024 |.179755|5.260824|

No post hoc biological trend model or contrast test. In AU, the late-to-early 1950–74 vs 2000–24 ratios change in different directions, and US/CA late ratios are more similar between periods. Do not treat these as population growth or true range expansion.

## Field-level diagnosis and bounded geometry repair
Nonempty focal geometry sources all failed original row-predicate check; empty CL CA yielded 36 all-zero geometry rows, not evidence of absence. Separate schema diagnostic run 48485435934, artifact16371128758, SHA256 ccf54d65f3e4597a6604284d879d4897d83da9d6d28bbb49f5d4fe03b8569795, both CRCs pass. Checked 1598 actual returned rows in six CA/CV × CA/US/AU query samples. SpeciesKey, countryCode, basisOfRecord all match; every returned occurrenceStatus is DETECTED despite the backwards-compatible PRESENT search filter. GBIF official release notes for November 2026 https://www.gbif.org/release-notes confirm migration to Detected/NotDetected and filter compatibility. Darwin Core occurrenceStatus modified May 26 2026 https://dwc.tdwg.org/list/#dwc_occurrenceStatus. This is a documented vocabulary change, not outcome-dependent eligibility relaxation.

Geometry-only replay code 2df518b6 and workflow 8ffd3385, run 48485828698, reads the eight original checksummed count archives, retrieves only focal geographic records and checks exact per-year count replay; original raw status retained in snapshot hash, accept PRESENT or DETECTED only, exclude ABSENT/NOT_DETECTED. No family re-query or changes to quality thresholds, sample-depth metrics, windows or geographic grain. Current empirical geometry output pending. Do not claim a geographic trajectory until all row, pagination, count and quality gates pass.

## Direct prior focal historical evidence
Mosena, Steinlein & Beyschlag (2018) Flora 242:45–52, https://doi.org/10.1016/j.flora.2018.03.002. Published abstract and accessible accepted-manuscript table checked. Specifically analyzed CA in five northwestern US states (Idaho, Montana, Oregon, Washington, Wyoming), 1476 focal specimens and 25260 total specimens of ten native reference species. Earliest CA specimen in their dataset 1889, Clatsop County, Oregon. Their Table 1 middle-segment cumulative county slope CA 1.79 vs native reference 1.37; reported comparison P=.021 (original method, not our reanalysis). Earlier/late slopes .60/.68. A regional first record is not a continental first arrival. The local CA expansion history is already studied; no claim that reconstruction itself is new. Historical geographic/annual-climate trajectories should be interpreted against this published precedent and source-event evidence in PR229.

Robeck et al. (2024), https://doi.org/10.1038/s41559-023-02313-4, data-availability text explicitly states minimum deposit is naturalized species lists, not necessarily individual lag estimates. Do not substitute generic mean lag for a focal estimate. Prior PR229 Robeck deposit identity check failure is preserved. New Zealand review https://doi.org/10.1007/s10530-020-02224-6 notes provincial thistle-control ordinances in the 1850s, earlier than published botanical records (CV1867, CA1878). Source evidence for first documentation, introduction and expansion remain distinct.

No R3/R4 estimator or manuscript change. All geometry outcomes, including sparse support, and source failures retained; no further threshold search.
