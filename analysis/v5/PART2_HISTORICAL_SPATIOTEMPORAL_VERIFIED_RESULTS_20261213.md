# Verified historical/spatiotemporal reciprocal transfer — final fixed analysis (2026-12-13)

[Run 49057545408](https://github.com/zuizui0223/azami/actions/runs/49057545408), head 62955167147c41a53dfb698abdf661db4525b34d, all 12 jobs SUCCESS. Independently downloaded all 12 aggregate ZIPs and verified their published SHA256 digests and 120 member CRCs; 583936 numeric identity checks, max absolute error 4.16334e-16. Original cohort and component replay, coverage accounting, bilateral support, score algebra and six-tail summaries checked. 4660 scored ordered comparisons (including self-controls, distinct periods and depth sensitivities), 65240 score rows, 11710 matched-category rows (including failures), 1454 coverage rows. These are not independent invasions.

## Scored pair counts (all + recent panels)
| Species | Scheme | Depth32 | Depth64 |
|---|---|---:|---:|
| CA | component | 29 | 23 |
| CA | nested TDWG3 | 1582 | 685 |
| CA | historical anchor 100km | 6 | 5 |
| CA | historical anchor 250km | 45 | 16 |
| CV | component | 74 | 57 |
| CV | nested TDWG3 | 1535 | 603 |

## Spatial versus temporal prediction differences
Nested TDWG3, observer weight, six-tail average Brier, donor prior corrected. Contrast is error of other-region same-period model minus same-region other-period model, within the same supported target records for each contrast. Restrict the descriptive depth sensitivity to common target-region/period labels (the actual sampled records and donor pools differ across depths). Equal target-label means:
| Species / target range | shared labels | depth32 | depth64 |
|---|---:|---:|---:|
| CA native | 11 | +.000123 | +.001182 |
| CA introduced | 19 | +.000178 | +.000054 |
| CV native | 10 | +.000284 | +.000930 |
| CV introduced | 20 | +.000242 | +.000625 |

All eight descriptive means positive. Sign agreement across depths 63.6/57.9/80.0/85.0% respectively (not necessarily positive; agreement includes both-negative). Additional period mismatch across different regions is not consistent. Fine-scale target-level intervals available only for a small subset (minimum eight 5-degree blocks); no region-level uncertainty was estimated. Cannot infer a universal spatial>temporal effect or temporal stability since introduction. Contrast refers only to 2018–21 and 2022–25 photographs.

## Cross-range transfer beyond normal geographic turnover
Prior-adjusted cross-range minus within-range other-region donor Brier loss, equal target labels common to depths, all-date panel:
| Species / target range | shared target labels | six-tail depth32/depth64 | high chroma depth32/depth64 |
|---|---:|---|---|
| CA native | 15 | -.000075 / -.000301 | +.000648 / -.000211 |
| CA introduced | 13 | -.000403 / -.000035 | +.002000 / +.000374 |
| CV native | 9 | +.000805 / +.000342 | +.001096 / -.000981 |
| CV introduced | 14 | -.000150 / +.000255 | +.000911 / +.000148 |

CV recent same-period cross-range penalty for high chroma is positive in target-label means at both depths (introduced n9: +.000457/+.004957; native n10: +.001068/+.003552), but only 3/9 and 3/10 labels retain the same sign across depths. In the 64-depth recent introduced high-tail contrast 7/9 positive, but none has >=8 target bootstrap blocks. All-date CV introduced high-tail means small; 5/14 targets positive at depth64. No robust invasion-specific excess beyond ordinary regional turnover; not an equivalence test. Earlier full-range RF range specificity remains a pooled descriptive predictive result, not a population-level or invasion-caused effect. The regional diagnostic uses different (smaller, equal-depth) donor libraries and subsets; magnitudes are not directly comparable to PR303.

## Historical site support
100km CA scope 504 native/2777 introduced records; no scored cross-range pairs at either depth. At 250km scope 2358 native/7351 introduced records; depth32 supports exactly four directed cross-range comparisons: I1 to AB4 (50 targets, 3 blocks), AB4 to I1 (32,3), I1 to ON2 (32,2), AB4 late to I1 late (54,3); depth64 supports none. No cross-range vs within-range matched category comparison at either anchor radius. Not genetically matched populations. No ancestry or residence-time estimate.
2012 microsatellite primary study (10.1111/j.1365-2699.2012.02746.x) examined 43 European and 15 North American populations, 1522 genotyped, 1146 retained after quality/clonal correction; source and admixture hypotheses refer to sampled populations. 2013 Table 1 (10.1111/nph.12258) all ten coordinates verified. Exact 2012 appendix coordinates not recovered at this check. First-record dataset has 33 strict focal entries, often national context only; no individual age assignment, no regression of phenotypes on assumed arrival dates.

## Scientific disposition
Keep spatial/temporal transfer as an exploratory support-limited calibration of the pooled PR303 finding. Main conclusion remains shape repertoire sharing and partial seasonal reconstruction, with heterogeneity of conditional predictive transfer; do not upgrade to evidence of local adaptation, changes over centuries, independently replicated invasion events or causal source lineage. No new predictors, no threshold rescue, all negative/unsupported comparisons retained. No changes to main or manuscript.