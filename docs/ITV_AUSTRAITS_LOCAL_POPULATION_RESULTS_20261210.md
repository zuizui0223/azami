# AusTraits local-population support — results and independent target gate (2026-12-10)

Run [48502787557](https://github.com/zuizui0223/azami/actions/runs/48502787557), job 149001013246, implementation 0f453caa, workflow dd394285, all steps success. Actual successful logs read. Aggregate artifact 16381580328 (2351 bytes), API-reported SHA256 76163e5dc2554384af60c49366cb611785175254615c9fde74f3695cad07d553; not independently reopened this turn. Pinned AusTraits 8.0.0 parquet MD5 77de5e8d10b87daedcea85211ee303c3, 602398 selected rows, 75746 eligible field/adult/individual measurement records, zero ambiguous population coordinates or ambiguous individual locations under fixed identity screen. 24 single and 132 pair support rows. This is a distinct local-ITV estimand, not a relaxation or successful replication of prior nested geographic holdout.

| Trait | qualifying local populations (>=4 individuals) | taxa >=2 locations and coordinates | taxa >=3 |
|---|---:|---:|---:|
| LMA |1633|253|89|
| leaf area |1182|174|59|
| leaf N/dry mass |493|78|23|
| seed mass |356|52|8|
| LDMC |650|43|17|
| wood density |392|36|15|
| fruit dry mass |73|13|8|
| inflorescence length |32|0|0|

Four primary matched raw-or-within-individual-mean pairs pass the fixed 25 common taxon gate: LMA/leaf area 1148 common eligible populations overall, 173 taxa >=2 locations, 58 >=3; LMA/N 434,67,21; LMA/LDMC 645,42,17; N/leaf area 236,38,10. Raw-only sensitivity passes LMA/leaf area 452,65,25 and LMA/N 330,47,14. These are source taxon names, not accepted species after a taxonomic freeze. Same population keys do not establish same individual measurements across traits. No matched reproductive/vegetative comparison passes. No climate effects.

## Independent targets — feasibility, not effect search
1. Native-range polygon benchmark: Rahimi & Jung (2026), Scientific Data, doi:10.1038/s41597-026-08979-2, version 1.1 Zenodo 23901323; species_native.csv has native range-derived climatic summary metrics, not independent herbarium occurrences; tier A/B appropriate for breadth. CC BY-NC 4.0. Audit actual source version/headers and exact match counts before selecting fixed outcome definitions. Use only if source accessible and at least 25 matched accepted binomials; availability correction and polygon range bias separate limitations. Not a direct test of invasions.
2. Occurrence-derived woody benchmark: Kindt (2023), GCB doi:10.1111/gcb.16914, TreeGOER version 2024.07 Zenodo 13132613, taxonomy md5 0342656bfcc2166b5cec7c115797f31f. Global cleaned GBIF 2021 occurrences, quantiles for multiple climate variables. Exact-name overlap, record coverage and duplicate/conflicting names first; global occurrence ranges are not necessarily Australian-native ranges or independent from specimen-linked trait records. Treat as distinct benchmark, not substitute for native-range hypothesis. Check independent observation/source overlap where possible. No effect-based selection. If coverage insufficient or source cannot be authenticated, preserve failed gate.
3. Andrew et al. (2022) doi:10.1111/geb.13501 uses 2.9m cleaned Australian herbarium occurrences; cleaned records/modelled distributions are available on reasonable request, public replication data on Dryad doi:10.5061/dryad.qz612jmhd. Do not assume source file contains observed niche width. Prior Dryad HTTP401 not bypassed. Moulatlet et al. (2025), PNAS doi:10.1073/pnas.2517585122, Zenodo 17467476, provides niche/range summary keyed by anonymized species IDs in dataNOspecies.csv per authors' README, not yet an exact named-species join.
4. Before fitting, freeze the exact target column/units, roster, taxonomic matching rules, trait estimand (mean of population-specific log variance based on equal fixed 4-individual depth, not CV pooled across populations), mean trait baseline and study/sample coverage, climate/geography/availability confounds, family-disjoint validation and matched comparisons. Native/introduced expansion requires a separate range-status dataset. Do not infer adaptive capacity from observed niche association.

This note and next source audit do not alter completed Azami results, main or manuscripts. No new ecological estimates.
