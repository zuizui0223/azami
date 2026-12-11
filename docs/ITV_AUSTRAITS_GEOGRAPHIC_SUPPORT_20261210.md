# AusTraits external Stage C — verified geographic support and alternative estimand

2026-12-10 JST. [Run 48502261998](https://github.com/zuizui0223/azami/actions/runs/48502261998), job 148999202366, source 88a02b9dfd03cacc5a8dbb609ca548d784af7cca. Source-free tests and actual source audit succeeded. Aggregate artifact 16380368955, API-reported SHA256 20d46e1e00a6a21c76b2fa91a9981828a82bfe225291c446411f3cebc1564b75, 4906 bytes; receipt and tables read from job log, artifact ZIP not independently reopened. The source file itself was downloaded and checked against the published MD5 77de5e8d10b87daedcea85211ee303c3. AusTraits 8.0.0 record 24543275, 77491681 bytes, 2450777 records; cite Falster, Gallagher et al. (2021), doi:10.1038/s41597-021-01006-6 and original datasets. All required columns present; 11 of 12 fixed trait names present, inflorescence_diameter absent. Selected 602398 rows, eligible positive georeferenced adult field individual raw/mean measured records 75746; no ambiguous multi-cell individual identities. Exact dataset, taxon, population and individual keys; no source rows exported.

| Trait | eligible records | unique individual-cell | taxa >=4 fine cells | taxa >=8 fine cells | taxa nested potential |
|---|---:|---:|---:|---:|---:|
| leaf_mass_per_area |15724|15248|21|2|1|
| leaf_area |11416|11285|14|1|1|
| leaf_N_per_dry_mass |6706|6314|11|0|0|
| leaf_dry_matter_content |5506|5277|10|0|0|
| wood_density |5962|5690|8|1|0|
| seed_dry_mass |29081|28981|1|0|0|
| inflorescence_length |260|260|0|0|0|
| fruit_dry_mass |1091|1091|0|0|0|

Plant height, reproductive height, petal length and inflorescence diameter have zero retained usable records under this screen; this is not absence from AusTraits in general. No trait has >=25 nested-potential taxa, either within study or pooled. Across all 264 paired support rows, zero potential passes. Best pooled LMA/leaf area common support 1113 taxon-cells, 14 taxa >=4 cells, 1 >=8, 1 nested potential. LMA/LDMC 10/0/0, LMA/leaf N 10/0/0, LMA/wood density 8/1/0. One-degree cells may contain multiple populations; the numbers are not within-population variance estimates. Taxon name labels have not yet been rolled to accepted species. Keep frozen stop decision; no fit, no threshold change.

## Distinct next estimand, frozen before new support outcomes

The old design predicts climate breadth from geographic halves of the same trait records; insufficient geographic replication blocks it. A genuinely distinct design uses local population ITV from trait measurements and independent occurrence-derived species niche width from a different source (e.g. ALA or a published occurrence-only dataset, taxonomy and duplicate/source audits required). This allows evaluation of the local component only, without treating the sampled trait-site range as the species range. It does not estimate between-population ITV, cannot replace Azami Stage B, and cannot demonstrate causality or predict invasion niche expansion without additional data.

Pre-effect feasibility: retain exactly prior field/adult/individual positive-value criteria and unit gates. Use complete dataset × taxon × population × location keys, deduplicate individual IDs; a local population requires >=4 distinct individual IDs for each trait. Matched traits require the same population keys but not necessarily the same individuals. Require >=2 eligible populations at distinct dataset-location keys per taxon (and check distinct rounded geographic coordinates) and >=25 common taxa for paired predictive comparison. Also inventory the stricter >=3 populations sensitivity; no inferential work if gate fails. Keep only matched population coverage for any future comparison. Independent occurrence niche target has not yet been acquired; native status, taxonomic ranks, growth form, study confounding, sampling precision, geographic availability and target-source overlap remain required gates.

Literature distinction: Kuppler et al. (2020) GEB doi:10.1111/geb.13077 (final 18401 local CV estimates, 2822 species, 2372 locations) already shows climate associations stronger in vegetative than floral traits, and variable direction. Do not claim that difference as novel. The Dryad abstract at doi:10.5061/dryad.b8gtht78h uses different counts; its actual files not yet obtained. Andrew et al. (2022) GEB doi:10.1111/geb.13501 models climate limits of trait combinations for 6747 Australian native plant species; independent climate-data provenance and actual niche endpoints need inspection before considering reuse. No new ecological effect or manuscript change.
