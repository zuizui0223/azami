# FirstRecords v4.0 — verified focal chronology and pinned WCVP compatibility audit (2026-12-10 JST)

## Executed public-source recovery
Original run 48477386961 failed UTF-8 decoding. Repair b3d8cef verified all three publisher MD5s and parsed 90,023 main / 56,971 taxonomy / 557 location rows, but failed because a focal location ID was blank (run 48480384304). Repair 9ce82e4 retained linked and unresolved records separately, without imputing any location, taxon or year. [Run 48480530413](https://github.com/zuizui0223/azami/actions/runs/48480530413) SUCCESS. Actual aggregate ZIP 16370825758 downloaded locally, SHA256 f153b1637efb638f3b403a3d8784fbefe7142d8ca31f1c31cc0a4f798699591c verified, all eight members CRC pass. Original three checksums match the official version 4.0 deposit (https://doi.org/10.5281/zenodo.18759840). 33 strict species rows, CA14/CV19, all 33 four-digit standardized years, unique species/location strings, 32 linked taxonomy/location IDs, one CV row with blank locationID. Six separately retained CA infraspecific candidate rows (albiflorum1, arvense2, integrifolium1, vestitum2), not merged with the species-level introduction history. All 33 taxonIDs linked. Main source required reversible Latin-1 byte mapping; mixed-encoding strings remain, including mojibake in location/citation. Use verified UTF-8 location-table name for display via exact ID; do not claim all source strings decoded semantically. Original dates and source strings retained in artifact. No full source redistribution.

Official usage cautions: Renard Truong, Essl & Seebens (2026), NeoBiota 110:1–20, https://doi.org/10.3897/neobiota.110.198728, published 21 Oct 2026. Confidence indicates precision of original temporal expression, NOT source credibility. Standardized years can be randomly chosen within an interval; first documentation is not arrival, establishment or independent introduction event. Cite deposit and underlying source. The United States CA entry is 1600 with verbatim '1600s (Lakoba et al (2020))', low confidence, not exact year. CV Finland 1843 represents 1800–1899. CA high/low confidence13/1; CV high/medium-high/low15/3/1. These counts precede independent geographic and authority checks.

## Actual frozen WCVP/TDWG authority cross-check
Downloaded original authority artifact 12244160272 (ZIP SHA256 ec0e3b67c2fb81d4d1dd8a9215585e4523abcbf8085959854ec80dc826a56ca1; internal native_sources_350.json SHA256 a5bf23efffbf8e8f9459d5c3391a0136adcedd8f9dbff0117caa969ab545c2bd). Exact accepted keys CA206745077/CV206739917. Used original native_range_status.py semantics: existing WCVP distribution with blank establishmentMeans is native; absent row unlisted, NOT native or introduced. This is the authority used in the actual analysis, not a newly scraped current taxonomy. Compared only clearly corresponding labels or contextual candidates with explicit scope mismatch, never assigned a national date to each state/island or observation.

| Species | FirstRecords region (ID if linked) | Standardized year | Candidate TDWG3 | Frozen authority status at candidate code | Scope |
|---|---|---:|---|---|---|
| CA | Australia (20) |1888|—|not evaluated|national/coarse|
| CV | Australia (20) |1770|—|not evaluated|national/coarse; historical source audit|
| CA | Azores (200) |1984|AZO|native|label-equivalent candidate|
| CV | Azores (200) |1838|AZO|introduced|label-equivalent candidate|
| CA | Bulgaria (32) |1500|BUL|native|label-equivalent candidate|
| CV | Canada (48) |1832|—|not evaluated|national/coarse|
| CA | Chile (51) |1937|—|not evaluated|national/coarse|
| CV | Chile (51) |1850|—|not evaluated|national/coarse|
| CA | Crozet Islands (15) |1978|CRZ|unlisted|label-equivalent candidate|
| CA | Falkland Islands (85) |1949|FAL|introduced|label-equivalent candidate|
| CV | Finland (83) |1843|FIN|native|label-equivalent candidate; low confidence|
| CV | Hawaii (255) |1909|HAW|introduced|label-equivalent candidate|
| CA | India (118) |1847|IND|native|scope mismatch/context only|
| CA | Japan (132) |1960|JAP|native|scope/taxonomic conflict; context only|
| CV | Japan (132) |1960|JAP|unlisted|scope/authority mismatch; context only|
| CA | Kerguelen Islands (16) |1996|KEG|unlisted|label-equivalent candidate|
| CV | Lord Howe Islands (3918) |1962|—|not evaluated|no direct mapping|
| CV | Mexico (159) |1986|—|not evaluated|national/coarse|
| CA | New Zealand (188) |1878|—|not evaluated|national/coarse|
| CV | New Zealand (188) |1867|—|not evaluated|national/coarse|
| CA | Réunion (206) |1982|REU|unlisted|label-equivalent candidate|
| CV | Réunion (206) |1975|REU|introduced|label-equivalent candidate|
| CV | Saint Pierre and Miquelon (225) |1940|—|not evaluated|no direct mapping|
| CA | South Africa (273) |1917|—|not evaluated|national/coarse|
| CV | South Africa (273) |1898|—|not evaluated|national/coarse|
| CA | South Korea (139) |1995|KOR|native|South Korea != TDWG Korea; context only|
| CV | South Korea (139) |1997|KOR|introduced|South Korea != TDWG Korea; context only|
| CV | Sweden (231) |1769|SWE|native|label-equivalent candidate|
| CV | Taiwan (248) |2019|TAI|introduced|label-equivalent candidate|
| CV | Tasmania (21) |1837|TAS|introduced|label-equivalent candidate|
| CA | USA (256) |1600|—|not evaluated|national/coarse; verbatim 1600s|
| CV | USA (256) |1860|—|not evaluated|national/coarse|
| CV | New Amsterdam and St Paul (blank) |1974|ASP|unlisted|unresolved ID; context only|

13 label-equivalent candidates: six introduced, four native, three unlisted. Six context-only entries and 14 not directly mapped. Even six matching introduced candidates do not establish photographic support, reliable chronology or independent event count. Broad national entries should later be matched at explicitly defined country support, with local TDWG3 dates not assumed. As additional status context only, frozen CV has no distribution rows for the TDWG New Zealand North/South or Chile Central/North/South units; Juan Fernández Is. is explicitly introduced. This is a concrete limitation of the fixed cohort authority, not evidence of absence from those countries. Do not silently reclassify existing analysis.

## Historical and taxonomic contradictions
- CA Japan: FirstRecords 1960 (Robeck et al. 2024); NIES says 1970s or later, origin unknown (https://www.nies.go.jp/biodiversity/invasive/DB/detail/81010.html). Morita (1981), Journal of Japanese Botany 56:128, reports his own first find in Hokkaido in summer 1976 and discusses confusion with native Ezo-no-kitsune-azami: https://www.jstage.jst.go.jp/article/jjapbot/56/4/56_56_4_7215/_pdf/-char/ja . Not a nationwide first-arrival estimate. POWO treats C. setosum as a synonym of C. arvense var. arvense (https://powo.science.kew.org/taxon/195995-1), and includes Japan/Korea/Azores/Bulgaria/India in CA native distribution (https://powo.science.kew.org/taxon/195034-1). The broad taxonomic concept matters. Do not assign introduced age to CA Japanese records classified native under the fixed authority.
- CV Japan: FirstRecords 1960, NIES first record in 1960s Hokkaido and North American origin (https://www.nies.go.jp/biodiversity/invasive/DB/detail/80470e.html); pinned JAP is unlisted. Separate biogeographic/taxonomic reconciliation is needed before making an alternative cohort.
- CV Australia: FirstRecords 1770, cited Robeck et al. (2024), https://doi.org/10.1038/s41559-023-02313-4. Source paper concerns detection lag; exact basis of the species/location 1770 date not yet recovered. Kloot's South Australian historical review (https://data.environment.sa.gov.au/Content/publications/JABG02P195_Kloot.pdf) documents 1841 recollection and early Tasmania introduction; 1837 Tasmania in FirstRecords. Local 1841 is not a national first-arrival constraint; keep the disagreement and do not silently replace or infer exact arrival.
- Source precision, geographic resolution, original identification and independent documentation are separate gates. FirstRecords coverage is sparse; absence of CA Canada entry is not absence of CA in Canada. Regional age is confounded with geography, introduction pathways and sampling. 33 rows are not 33 independent invasions.

## Temporal support stage
A distinct metadata-only audit of exact 161089 eligible raw observations was fixed in 538834e0 and implemented ccf842db; workflow 62bcc7bb, run 48480786463. Dates are original reported metadata, not authenticated historical capture. Fixed early 2018–2021 and late 2022–2025 windows; TDWG3 region, same calendar month, symmetric <=100km raw proximity, >=20 records/8 observers per window and disjoint global-half sensitivity. No trait outcome search. Both synthetic and protected source restoration stages passed as of current check; empirical support tables not yet obtained. No phenotype fit, actual historic join or changes to R3/R4, main, figures or private manuscript. The newly found authority discrepancies must be acknowledged before any residence-age analysis.
