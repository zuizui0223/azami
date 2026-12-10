# Historical herbarium geography — complete verified replay (2026-12-10 JST)

## Execution
See [original count/source audit](PART2_HISTORICAL_HERBARIUM_COUNT_RESULTS_20261210.md). Fixed design ccd38042, initial arithmetic repair e7bd1252, separate schema diagnostic 60bc7f93. Geometry-only replay 2df518b6 / workflow 8ffd3385, run [48485828698](https://github.com/zuizui0223/azami/actions/runs/48485828698), all eight jobs SUCCESS and all sixteen species/country receipts complete. No rerun of the family or focal count analysis. Exact original annual count replay for each species/country, original accepted Backbone keys and search predicates retained; only documented November 2026 positive-detection alias corrected. Both statuses accepted, no nondetection. Actual eight output ZIPs independently downloaded, SHA256 and all 32 CRCs verified:
| Country | Artifact | SHA256 |
|---|---:|---|
| US |16372586178|b1b4560df4d28f2a22945227bb10812e198fccfdd4900a3e3df3d8e608e46d8c|
| CA |16371149190|1fa76a0b0f97ada1c8af1995eb927ce7ad28fca4021e85dbe69bd76b4a30d17d|
| AU |16372766650|6284a691e8f20a4e233d08871ad465f7488c997b6017583c3db3a307acafcf05|
| NZ |16372911148|28d97963980229df11d80a0c94203c4ad6436046740a807e1c25dede089e42e5|
| ZA |16372971963|fea246b33d60db632ad503b384c97f3ecf5bb11d72175fe06f432ef89fe39e01|
| CL |16372761635|f61039ada08dbb5423b857f33b5e8b825531b1382050da18a17b3aa99d265c70|
| GB |16372321784|265e7f7c7f65caf684620560e0637f0aade763bd485b4283efc880cf60a7911e|
| DE |16371428387|c16c8f647af75e6995e76bdee2aa21ede56752b01e5dc584361ae5ca850ad9ca|

Read all 576 geometry rows and 16 inventories; independently verified exact source totals, unique keys, original per-year replay receipts, status counts, eligibility nesting, events versus cell counts, cumulative new-cell identity, fixed n=30 support and upper bounds of rarefaction. Full coordinates not exported; no independent re-georeferencing or raw record refit outside runner.

## Quality and temporal support
11,230 georeferenced/no-geospatial-issue-filter source rows; 80 excluded by known uncertainty validity/25km gate; 1,096 duplicate approximate date/location events removed; 10,054 retained approximate collection events. Of these 5,556 have known accuracy <=25km. Not a count of unique specimens or plants: year/month/day and rounded 0.01° coordinates define approximate collection-event thinning. Unknown uncertainty retained only in primary; known-accuracy restriction separately reported. 1800–2024 nine complete 25y windows. Explicit scope GBIF country code (not WCVP regional nativity and not independent introductions). The source excludes non-specimen observations.

| Country | CA events / known | CV events / known | CA earliest eligible year | CV earliest eligible year | CA cumulative 100km cells through 2024 | CV cumulative 100km cells through 2024 |
|---|---:|---:|---:|---:|---:|---:|
| US |3413/2184|3361/2154|1822|1853|442|507|
| CA |635/169|348/54|1821|1821|189|113|
| AU |77/73|772/713|1888|1878|26|188|
| NZ |120/2|201/7|1880|1873|35|47|
| ZA |2/0|203/7|1954|1898|2|65|
| CL |0/0|13/0|—|1967|0|7|
| GB |178/107|113/61|1816|1819|38|31|
| DE |432/15|186/10|1817|1838|40|39|

Earliest eligible year differs from earliest all-record year after geography/quality requirements. Earliest record not verified arrival. Zero coverage not species absence. Cumulative counts grow by construction and reflect documented, not occupied, geographic cells.

Fixed n=30 event rarefaction supported in 45 country-species-period combinations of 144 for primary quality, 20 for known-accuracy sensitivity (same roster at 100/200km); twelve of sixteen country-species contexts have >=1 supported period primary, four have >=1 known-accuracy period (US both species, AU CV, Canada CA). Many regions cannot support a continuous century-long trajectory. AU CA has no supported n=30 period even though total events77. No changing depth threshold.

## United States: documented geographical breadth and fixed-depth comparison
| Period | Cumulative 100km cells CA/CV | Expected cells in 30 events CA/CV | Known-accuracy expected cells in 30 events CA/CV |
|---|---:|---:|---:|
|1875–1899|74/69|23.029905/22.748516|20.681683/21.006470|
|1900–1924|124/132|23.483630/25.575906|22.372201/24.579326|
|1925–1949|182/222|23.512266/25.375121|21.924365/24.309515|
|1950–1974|314/350|26.070686/26.331680|25.243466/25.538198|
|1975–1999|392/445|27.269692/27.605058|26.741387/27.241077|
|2000–2024|442/507|26.122351/26.000513|25.561448/26.535822|

The six consecutive supported periods are shown rather than selecting only endpoints. Both species have higher late expected documented-cell count than in 1875–1899 in both coordinate-quality specifications and both spatial grains. Primary 100km increase +3.092446/+3.251997 expected cells; known accuracy +4.879765/+5.529352. Primary 200km 17.928075→23.147200 / 18.119692→22.612440; known accuracy 15.849533→22.269608 / 16.874081→22.940326. Relative to cumulative counts, fixed-depth change is modest and the latest period is not the maximum. This is descriptive, not a formal time slope, detection-corrected occupation, rate, or plateau test. Sampling-location selection and changed georeferencing can still explain shifts. US includes Hawaii if coded US; not identical to mainland or Mosena's five-state geography.

AU CV five consecutive supported periods 1900–2024, 100km expected cells21.946/24.572/23.398/26.700/24.536; 200km17.564/19.426/19.179/21.525/19.827. Known-accuracy sensitivities have same first-to-last positive ordering, but intermediate values fluctuate. No rarefaction contrast for AU CA. No universal trajectory inferred from these examples; all576 rows retained. Do not equate family count ratio (temporal collection composition) with spatial effort correction.

## Interpretation and next evidence gate
This is a reconstruction of documented specimen geography with a fixed sample-depth diagnostic, not of true range size. Delisle 2003 and Mosena 2018 used spatially explicit native reference collection curves, unlike the family-level count denominator here. Their stronger adjustment is the benchmark for a later inference. Actual first-arrival and lags are not identified. A time-varying environmental niche analysis should first use a matched spatial collecting-reference or explicit available/sampled cell distribution with adequate support, then evaluate constant-climatology occupancy as distinct from historical weather. For historical flowering traits, herbarium preservation, flattening, stage and color alteration prevent assuming image-frame angle/chroma comparable to living photographs. Historical climate/phenotype data were not fitted here. No new climate model, causal inference, p-values or main/manuscript/locked R3/R4 changes. The historical record layer is distinct from the recent photographic temporal hierarchy.
