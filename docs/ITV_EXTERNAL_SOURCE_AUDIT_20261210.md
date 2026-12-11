# Independent ITV benchmark — external source and matched support audit (2026-12-10 JST)

Objective: test whether the predictive utility of intraspecific trait variation differs across functional traits using independent datasets, without revising the completed Azami Stage B, searching its outcomes or lowering its support criteria. This audit does not estimate a climate-trait relationship.

## Source 1: Cao Pinna et al. (2025)
- Paper: Global Change Biology, doi:10.1111/gcb.70379; final sample 80 alien vascular plant species. Dryad doi:10.5061/dryad.cc2fqz6gc; deposit describes 85 initially selected species. Global TRY-derived trait means/CVs, not necessarily native-range ITV; species-level estimates cannot reconstruct within-/among-site variance.
- External source audit run https://github.com/zuizui0223/azami/actions/runs/48498644552, job 148987139277. Public API dataset/version/file inventory reached, but download failed with HTTP 401 for https://datadryad.org/api/v2/files/4206574/download. No files obtained for reanalysis. No credential or access workaround. If the data are provided through the repository's authorized download mechanism, audit their exact version, final cohort, headers and missingness before fitting. Do not copy published coefficients as new results.

## Source 2: Tundra Trait Team (Bjorkman et al. 2018)
- Data paper doi:10.1111/geb.12821; public dataset under CC BY 4.0 according to source README; cite original authors and contact substantial contributors as recommended. TraitHub commit 3c45bd4494b65a0407b2b165ea9fa6bf154155d8, data_final/TTT_cleaned_dataset_v1.csv, bytes 22757321, SHA256 30d3a39303ffe92004c4ca4da7ee143dd7c37a667e3dc85ec9413fcc530552c5.
- Actual parsed rows 91970; 1005 distinct nonmissing source name labels, not the paper's 978 reported species; reconcile names/ranks before a species-level fit. 91259 rows pass positive finite value, coordinate and individual-ID checks. ValueKindName Single 72972, Individual Mean 6433, Maximum in plot 6819, Plot mean 2942, Site specific mean 2804, over full source. Keep different grains separate.
- Run 48498644552 job 148987139802 success, artifact 16379111456 reported digest sha256:832c517a0897c595b252cb33b13875908dc406f196083383a223dd8d5323ce73.
- Followup matched support run https://github.com/zuizui0223/azami/actions/runs/48498897409, job 148987982578, analysis and artifact upload success. Artifact 16379760581, reported digest sha256:ff600755984e2569f3ea91a383d80380214163805563f22bd2a1ed2193dfae83. Results below read from actual job logs; artifact ZIPs not independently reopened or hashed.
- Exact documented units, Single measurements only, distinct contributor/individual ID pairs within each taxon x 0.1-degree rounded site, at least four individuals/site. All 91259 screened rows in source have Treatment label "none"; no literal "control" records. This does not establish treatment metadata validity or experimental-control status. All-treatment support is descriptive; strict explicit-control support zero by definition. No other treatment recoding attempted. Co-occurring traits need not be measured on the same individuals.

| Trait | Single records | Eligible taxon-sites | Taxa >=4 sites | Taxa >=8 sites |
|---|---:|---:|---:|---:|
| SLA |9869|666|33|7|
| LDMC |6567|453|22|3|
| Leaf area |9424|583|24|1|
| Leaf N |2507|343|9|0|
| Vegetative height |17948|724|45|20|
| Reproductive height |5826|205|13|1|
| Seed dry mass |727|54|0|0|
| SSD |901|61|3|0|

Matched support (same eligible taxon-sites for both traits, no assumption of same individuals):
| Pair | common taxon-sites | taxa >=4 common sites | taxa >=8 common sites |
|---|---:|---:|---:|
| SLA / leaf area |572|22|0|
| SLA / LDMC |438|18|2|
| SLA / vegetative height |381|14|2|
| LDMC / leaf area |402|10|0|
| vegetative / reproductive height |146|9|0|
| leaf area / vegetative height |324|7|0|
| LDMC / vegetative height |199|6|2|

All 28 pairs (56 rows including explicit control) assessed; maximum common taxa 22 even under the four-site descriptive screen, and maximum 2 at eight sites. This is not equivalent to Azami's two-half nested geographic design, and falls below the existing 25-taxon minimum even before further geographic/observer/climate/taxonomic screens. Neither seed-mass benchmark nor a well-supported matched cross-functional prediction is justified. No WorldClim extraction, no climate effects, no fitted benchmark, no claim that ITV is unimportant. Retain as data-feasibility evidence. Do not relax thresholds in response to these counts to claim successful comparable validation. Next source should supply broader replicated multi-trait local observations, ideally independent occurrences and availability. Public large-scale data repositories such as AusTraits merit a distinct source/provenance audit; not yet assessed. Existing Azami Stage B and R1–R4 unchanged; no manuscript or main merge.
