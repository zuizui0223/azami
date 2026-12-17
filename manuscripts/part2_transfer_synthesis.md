# Part II | What does a flower tell us about its occupied climate?

## Main text

The among-taxon associations in Part I motivated a within-species prediction question. Given the distribution of climates occupied by a species in its introduced range, does knowing a flower’s chroma, orientation and outline help identify which climate it occupies?

We trained each model on 12,000 native records and evaluated every introduced record of *Cirsium vulgare* (44,077) and *C. arvense* (40,577). With bandwidth one native standard deviation and full conditional weighting, the geometric mean probability assigned to the observed climate fell relative to the species-only baseline in both geographic splits. The losses were 0.30–0.70% for *C. vulgare* and 0.30–0.33% for *C. arvense* with equal record weights. The direction persisted under observer weighting. Weakening the contribution of phenotype yielded small gains in some earlier sensitivity analyses. Native floral associations thus provided limited additional information for distinguishing occupied climates within the introduced range. The analysis does not establish that introduction disrupted these associations.

## Supplement | Why the reference distribution matters

We compared two scores for the same training design, evaluation counts and kernel. In the first, each range supplies its own climate candidates. In the second, the distant native and introduced samples each supply half the reference probability. Both scores are relative to their respective phenotype-free references. A and B hold out opposite geographic extremes. A is included only for prediction diagnostics because its geographic support is inadequate for adjusted range comparisons.

| Species | Split | Introduced candidates only | Shared candidates | Factor from changing the reference |
|---|---|---:|---:|---:|
| *C. vulgare* | A | −0.295% | −0.640% | −0.346% |
| *C. vulgare* | B | −0.696% | +0.353% | +1.056% |
| *C. arvense* | A | −0.303% | −0.738% | −0.437% |
| *C. arvense* | B | −0.329% | +0.803% | +1.136% |

For the observed climate, the conditional-to-baseline probability ratio equals a native similarity score divided by its mean over candidate climates. For each flower the shared-to-own ratio of these ratios therefore equals the own normalizer divided by the shared normalizer. The last column is 100 × expm1(mean shared log gain − mean own log gain). The factors combine multiplicatively. A positive shared score in B can arise even when the model fails to discriminate among introduced climates. The diagnostic compares aggregate results from matching code paths and counts. Individual record IDs were unavailable for direct comparison. We have no paired standard error for the shift.

## Supplement | Consistency across training designs

For the range-specific reference, the negative introduced gains passed a same-direction test across A and B in all four species-by-weight comparisons (Holm p ≤ 0.0221 across 12 tests). Only record-weighted *C. vulgare* showed consistent positive gain on randomly withheld native observers after correction. These tests use observer-clustered errors conditional on training and candidate pools. Spatial dependence across observers may make these errors optimistic.

For continuous gradients we compared geographic split B with western European training W. Under continuous overlap weighting the estimated introduced novelty gradient in *C. vulgare* was −6.82% in B and −3.49% in W per doubling of 1 + novelty (same-direction Holm p = 0.684). The introduced distance gradient in *C. arvense* was −3.33% and −0.88% per doubling of distance (Holm p = 1). None of the four direct species comparisons passed the cross-design test (minimum Holm p = 0.724). With 500 km spatial errors even equal weighting of all records gave no consistent species slope difference after correction (minimum Holm p = 0.179). These results do not establish separate climatic and geographic mechanisms for the two species.

One comparison warrants distinction. Under equal weighting and a shared candidate pool, *C. arvense* had larger gains in the introduced than distant native sample in B (+1.63%) and W (+2.16%, Holm p = 0.00039 across species and weights). Under overlap weighting the corresponding contrasts were +0.56% and +1.04% (Holm p = 1). The shared-reference comparison concerns relative performance between two test populations. It cannot demonstrate within-introduced discrimination or an effect caused by invasion.

## Statistical details and scope

This post hoc audit uses existing estimates. For each comparison we computed the maximum of the two one-sided normal p-values across designs separately for each direction. We doubled the smaller directional maximum and capped the result at one. This tests whether both designs support the same nonzero direction, permitting dependence across designs. It does not test equality of effect size. We applied Holm separately to the 12 prediction comparisons and, for each weighting and uncertainty estimator, to four species contrasts, eight within-species gradients and two range contrasts. The CSV also reports adjustment across all weightings within each family. The main gradient estimates use conditional 500 km spatial errors. The same observations recur across designs. This is a consistency audit, not independent validation. We selected the within-range question as primary based on its ecological interpretation after seeing results.

Run python replicate.py with pandas, NumPy and SciPy. The input files derive from the [matched predictions](https://github.com/zuizui0223/azami/actions/runs/49931795505), [continuous models](https://github.com/zuizui0223/azami/actions/runs/49949703931) and [joint species analysis](https://github.com/zuizui0223/azami/actions/runs/49974532436). The audit includes 138 cross-design comparisons. The output candidate_pool.csv also reports the distant native scores.
