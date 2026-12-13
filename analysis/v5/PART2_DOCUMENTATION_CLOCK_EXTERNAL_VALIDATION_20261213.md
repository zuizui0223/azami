# Historical documentation: explicit focal validation and published population anchors — 2026-12-13

## Existing empirical result, independently rechecked
PR311 run 49060129582, all four original archives and audit receipt re-opened. 19,089 deduplicated collection events; 161,089 contemporary records accounted for; 828 descriptive endpoint estimates, no interval under the frozen regional support gate. Primary 200 km introduced matches CA3 pairs/3 TDWG3 regions/879 photos, CV4 pairs/4 regions/2245 photos. Primary observer-weighted late-minus-early mean chroma in fixed reporting SD: CA +.040549, CV -.156447; high20_chroma frequency -.009303/-.031122. All nine introduced endpoints in both species reverse sign across the original observer-weighted specifications. These are exploratory matched differences, not historical trait measurements or arrival-age effects.

Supplementary aggregate calculation from clock_reliability.csv (all-qualified class, family support, both species and both range states):
| Grain | Original class | Original count | Same class in known-accuracy subset | Opposite | No decisive class |
|---|---|---:|---:|---:|---:|
|100 km|early|416|270 (64.90%)|3|143|
|100 km|late|485|210 (43.30%)|0|275|
|200 km|early|351|231 (65.81%)|4|116|
|200 km|late|263|123 (46.77%)|0|140|
The known-accuracy subset is not independent; dropping records can mechanically delay earliest documented year. Lower retention of late classes cannot distinguish collecting bias from biological range dynamics. No new threshold, classification or fit. Existing audit bundle SHA256 9dc29a215bf92662993622cd46d6f41f41b73687addd35df2bda0a075deacb5b.

## Focal literature validation
- *Plant invasions in New Zealand: global lessons in prevention, eradication and control* (2020), DOI https://doi.org/10.1007/s10530-020-02224-6, reports published botanical records of CV in 1867 and CA in 1878, yet provincial thistle-control ordinances in the 1850s (citing Worsley 1999). This illustrates focal-species documentation lag: botanical dates are not establishment dates. Ordinances are secondary-reported historical evidence, not newly inspected original statutes, nor exact species arrival dates.
- Guggisberg et al. (2012), DOI https://doi.org/10.1111/j.1365-2699.2012.02746.x: multiple European genetic contributions and likely introduction waves into North America. Publisher identifies Appendix S2 as voucher information in jbi2746_sm_AppendixS1-S3.doc; exact coordinate table still unavailable. No present-day ancestry assignments.
- Hodgins et al. (2020), DOI https://doi.org/10.1016/j.xplc.2020.100116 (PMC7748015), common-garden study in CA: introduced plants generally larger, several genetically based traits show latitudinal clines, no evidence of a performance/stress-tolerance tradeoff. Some findings involve number of flower heads, not our image-derived chroma, orientation or outline. This is separate experimental evidence motivating geographic source hypotheses, not direct validation of our floral traits. Sampling overlap with 2012/2013 cohorts must be checked before counting independent locations. Do not assume disjoint study populations.

## Source recovery checkpoint
Run 49065373324 succeeded operationally; actual artifact16654634745 verified SHA256 a4e2a781dcef8f4a4d37dd7a82b96f0ec974de3708932e4332779e39ef9559c2, receipt status source_retrieved_table_not_located. Europe PMC supplement archive SHA256 5411ff0280a41f6375d13b30b95ab3eb6acd7445374b1202e6ecd25d3f163e92; exact mmc1.pdf SHA256 3a1d5238ac069be193b999a85a852385ee40992f182a65469f4cbacab55bb7bd, 19 pages; no table candidates emitted. Changed only the public-source inspection at e54c45c6 to produce bounded visual page indexes for identical PDF plus detailed candidate pages, not any historical or trait model. Run 49065688013 underway at this checkpoint. No additional coordinates verified; no new empirical model. Keep 2013 ten verified anchors and all prior adverse outcomes.

## Interpretation boundary
Retain global full-cohort repertoire sharing/partial climate transfer as main result, with regional heterogeneity. Treat old/late documentation as a proxy for collection history, not residence time. A verified geographic ancestry link, exact matched sampling population, experimental trait measurement and fitness are different data types. No new predictor search, no manuscript/main changes.