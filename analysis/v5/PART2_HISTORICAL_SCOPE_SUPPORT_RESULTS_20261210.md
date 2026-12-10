# Historical scope and observation-support reconciliation (2026-12-10 JST)

This step follows the author's request to prioritize introduction history and time hierarchy, rather than reopening ecological model search. The current R3/R4 reporting lock and recent temporal comparison are unchanged.

## Completed aggregate-only check
Reopened actual local ZIPs 16370825758 (FirstRecords v4.0, SHA256 f153b1637efb638f3b403a3d8784fbefe7142d8ca31f1c31cc0a4f798699591c), 16354909785 (PR218 regional atlas, 009e226a9260a428c5bc839fcc6faf87b166f65c3c39a2026a277fbbf75fde87), and 12244160272 (frozen WCVP/TDWG, ec0e3b67c2fb81d4d1dd8a9215585e4523abcbf8085959854ec80dc826a56ca1). All CRCs passed. Read 150 mutually exclusive TDWG3 support rows (all-support/cell-observer) summing exactly to 40,577 CA and 44,077 CV introduced observations; 127 supported regional trait-density estimates. Geographic group membership verified against pinned TDWG names and level codes. This is an independent local aggregate calculation, not a new private-source fit.

A country first record can characterize a broad country context, not the arrival date of all component TDWG3 regions. Construct explicit, disjoint national-core unions for US excluding Hawaii; Canada; Australia (mainland excluding Norfolk; include Tasmania for CA, separate for CV because separately documented); NZ North/South only; Chile mainland; South African provinces; and Mexico. These are covered subsets of the fixed cohort, not exhaustive national inventories or exact historical source polygons. Do not assign a single historical date to each TDWG3 region or observation. Preserve direct island candidates separately. National-scope history validation, original dates and exact geography are still incomplete. No observer counts summed across regions.

| FirstRecords scope | CA standardized year / records | CV standardized year / records |
|---|---:|---:|
| USA excluding Hawaii | 1600s / 26026 | 1860 / 27129 |
| Canada | missing species-level first record | 1832 / 8792 |
| Australia (scope above) | 1888 / 138 | 1770 / 3630 |
| New Zealand North/South | 1878 / 801 | 1867 / 0 |
| Chile mainland | 1937 / 10 | 1850 / 0 |
| South African provinces | 1917 / 0 | 1898 / 2016 |
| Mexico | missing | 1986 / 63 |
| Falkland Is. | 1949 / 9 | missing |
| Azores | WCVP native; exclude | 1838 / 24 |
| Hawaii | missing | 1909 / 82 |
| Reunion | WCVP unlisted; exclude | 1975 / 2 |
| Taiwan | missing | 2019 / 18 |
| Tasmania | included in CA Australia | 1837 / 199 |

Counts 0 mean no records in *this fixed cohort and stated scope*, not species absence. Neither national 1770 for CV nor 1600 as an exact CA US date is accepted as a verified introduction date. Australia national date is contextual for mainland-only coverage and not a claimed mainland arrival. Canada CA is not missing from the photo dataset: its contemporary records simply lack a strict country-level species row in FirstRecords. Do not merge six infraspecific candidates without taxonomy reconciliation.

CA contextual linked coverage 26984/40577 = 66.50%; five occupied historical scopes, three have any supported subregion. US comprises 26026/26984 = 96.45% of this coverage. CV 41955/44077 = 95.19%; ten occupied scopes, eight have any supported subregion; US comprises 27129/41955 = 64.66%. Concentration index of counts, (sum n)^2/sum(n^2), is 1.074 and 2.119 scopes respectively. This is a descriptive concentration index, NOT a count of independent introductions, degrees of freedom or model-based effective sample size. Country coverage does not establish country-level TPD estimates: those would need new equal-support mixture construction, not means of subregion TVs.

Strict label-equivalent WCVP-introduced candidates: CA Falkland 9 records/9 observers, fails prior 20-record/10-observer gate; CV Azores24/21, Hawaii82/61, Tasmania199/130 pass; Reunion2/2 and Taiwan18/15 fail. Exact candidates cover 9 CA and 325 CV observations; supported exact candidates cover 0 CA and 305 CV. For CV three supported existing joint density overlaps to whole contemporary native reference: Azores .686623, Hawaii .743974, Tasmania .796444. These are three differently sampled regions, not a historical trajectory; Azores has no split-observer discrepancy estimate, Hawaii signed crossproduct negative. Do not interpret the order as an age effect or fit a correlation with n=3. Reusable checksum-pinned code part2_history_scope_support.py (a16a202b) implements the same geographic support audit and explicitly excludes nonintroduced exact candidates. Code committed after the independent local computation; no new protected-source run.

## The missing historical clock: lag and source events
Robeck et al. (2024), Nature Ecology & Evolution 8:477–488, DOI 10.1038/s41559-023-02313-4, abstract and data availability checked. 3,505 species and >5,700 species-region specimen series; estimated lag in 35%, average 40 years among series with lag, maximum 320. Climatic distributions often differed between estimated lag and expansion phases. This is not evidence of a specific lag in either focal species. Sampling changes and actual niche changes remain competing explanations in the paper. The public minimum dataset is species lists (DOI 10.26188/24782898), not automatically a complete specimen or per-species lag estimate archive. Do not derive a Cirsium lag by subtracting 40 years or assume a common lag.

Guggisberg et al. (2012), J Biogeogr, DOI 10.1111/j.1365-2699.2012.02746.x, abstract and full-text copy checked. North American samples share western-European ancestry; sampled Midwest populations also share an eastern-European genetic background. Ontario and Alberta samples share western-European private alleles. Most microsatellite diversity is within populations (90–95%, Table 2); 5% attributed to differentiation between ranges. The authors infer early western-European introduction and later eastern-European agricultural introductions. No Asian genetic samples, so source coverage limited. These are original marker-based results for sampled populations, not individual ancestry assignments for modern photographs. A US/Canada average age cannot distinguish these events.

Guggisberg et al. (2013), New Phytol, DOI 10.1111/nph.12258, Table 1: five introduced populations from Alberta, Minnesota, North Dakota and two Ontario populations compared to five European source populations from Hungary, Italy, Poland, Romania and Slovakia. Thus the published common-garden/transcriptome evidence is population-specific, not a global invasion comparison. This offers external motivation for a source-conditioned phenotype analysis but does not supply head phenotypes or current individual genetic memberships. A source sensitivity should keep sampled recipient and source populations distinguished from broad geographic proxies; do not select source region from the phenotype outcome.

Tiley (2010), J Ecol, DOI 10.1111/j.1365-2745.2010.01678.x: reviews multiple suspected accidental or intentional pathways in early colonial North America and nineteenth-century southern-hemisphere introductions. USDA FEIS C. vulgare (https://research.fs.usda.gov/feis/species-reviews/cirvul) distinguishes early eastern and later western North American records. No comparable population-genetic founder reconstruction for CV found in targeted search. Dates, pathway hypotheses and ancestry inference must remain separate evidence tiers.

Rönnfeldt et al. (2026), Nat Commun 17:416, DOI 10.1038/s41467-025-68023-6, Methods and published code v1.0.2 (https://github.com/UP-macroecology/Roennfeldt_PacificPlantInvaders_NicheAnalysis_2023/tree/v1.0.2) checked. scripts/07a_trait_data_time.R maps original older FirstRecords regional rows to eight broad reference regions, takes earliest year within each broad region, subtracts from 2023. Their continental residence predictor is not subregional arrival or a gene-flow time. Use this as a precedent for a coarse descriptive clock, not justification for multiplying replicates by photos. Their original supplementary data file is an independently available published benchmark, not new focal genetic evidence.

## Decision
Do not run a naive time-since-introduction regression. Current historical scope support is highly concentrated and exact matches sparse. Distinguish: (i) dated lineage origin; (ii) source-event sequence and admixture; (iii) first documented occurrence; (iv) lag/spread/establishment; (v) recent matched period and season. The earlier 2018–2025 analysis supplies only (v). Next evidence gate is external source metadata and historical specimen dates with correct identification and geographic coverage. No change to main, original R3/R4, diagrams, or private manuscript; no new phenotype model. 
