# Conditional chroma slopes and water-deficit hypothesis (2026-12-11)

Recomputed locally from actual PR267 aggregate ZIP16481686793, SHA256 9bf8a6719ea6dd12c2318d8f4ea28b17fed527f2319db560273e3b5ea2372ea5, all five CRCs pass. Use the fixed six-variable coefficient covariance, not independent regressions or selected observations. Original regional support and original fixed Matérn covariance remain unchanged.

| Grain | annual precipitation z | BIO15 slope | pointwise conditional 95% | nominal two-sided p |
|---|---:|---:|---|---:|
|1|-1|.285638404|[.149996438,.421280371]|.0000366978|
|1|0|.188863725|[.069464724,.308262725]|.001933609|
|1|+1|.092089045|[-.083658798,.267836888]|.304425345|
|5|-1|.285055516|[.085947949,.484163083]|.005015857|
|5|0|.203924686|[.042164961,.365684411]|.013478995|
|5|+1|.122793857|[-.091473497,.337061210]|.261339787|

Dry (-1) minus wet (+1) derivative contrasts: 1° +.193549359 [-.010282948,.397381666], p=.062731809; 5° +.162261659 [-.095505308,.420028627], p=.217285933. Algebraically -2 times the product coefficient, not a new independent interaction test. These illustrative fixed climate levels are not separate sampled dry/wet cohorts; local overlap is not certified. Significant dry slope and nonsignificant wet slope do not establish a significant difference. Do not select thresholds or retrospectively switch to a one-sided test. Conditional slopes are post hoc pointwise calculations, not confirmatory results. Existing negative curvature/geographic/hierarchical sensitivities remain.

## Distinct additional mechanistic question (design proposal only; no new fit)

CHELSA v2.1 official BIOCLIM documentation defines BIO15 as 100*SD(monthly precipitation)/mean(monthly precipitation), not drought severity. See https://www.chelsa-climate.org/datasets/chelsa_bioclim . Low annual P and high CV may be consistent with water shortage but do not establish its severity, timing, or plant water status. The experimental precedent Warren & Mackenzie (2001), doi:10.1046/j.1469-8137.2001.00159.x, compared pigmented/unpigmented morph performance under drought and watering; not evidence that Cirsium photographic chroma measures anthocyanin or that drought causes its change.

One targeted next test, separate from the interaction question: climatic water deficit over observation month and previous two months, D = sum(max(PET_m - P_m, 0)) on fixed 1981–2010 CHELSA v2.1 monthly precipitation and Penman–Monteith PET climatologies (official https://www.chelsa-climate.org/datasets/chelsa_climatologies ). Monthly precipitation source hashes and observation-date recovery exist in historical PR192; PET layers not yet verified or acquired here. Preserve exact photo IDs, coordinates, phenotype scales, regional medians, 1°/5° support, five-axis eligibility graph, weighting and original covariance. Before outcomes audit full date/precipitation/PET availability and common support. If missing, do not silently change the cohort; report explicit matched comparison with original six-column replay on that support. Define D at observation level before taxon-cell median aggregation, equal-taxon standardization. Add D alone to the original six-column R2 as a seventh fixed predictor, with chroma as sole focal endpoint and 1° primary/5° sensitivity. Keep original main effects/product, report fixed-covariance pointwise estimates, crossed taxon/geographic-block uncertainty, collinearity and all results. Prediction: positive D–chroma association if water-deficit hypothesis is consistent with geographic observations. No cutpoint/window/variable selection, causal mediation, proof of adaptive selection, soil-water stress or actual flowering-duration claim. Antecedent photo month is a proxy; long-term climate normals not individual-year weather. Do not fit more interaction variants solely to achieve significance. Existing adopted Part I and main unchanged.
