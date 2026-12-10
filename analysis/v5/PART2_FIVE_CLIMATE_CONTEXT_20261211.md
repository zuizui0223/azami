# Part II evidence checkpoint: high-chroma conditional enrichment, before full five-axis sensitivity

Current analysis is a continuation of PR258, not another search for a favorable model. Reopened actual locally mounted PR243 ZIP16386221015 (SHA256 a1abe903f072fad54748e1b3ff971c64a83d937b6745fbe13f2887b872699ec3) and PR258 ZIP16422195244 (SHA256 4ebadd672bce37951996c29155e0ca98f64dbc9baa27a9aca7f4dfd6575232b9), all CRCs pass. PR243 2880 summary/576 calibration/61920 effect rows, PR258 3456 transport/1296 strata rows. Independently checked residual identities <=3.331e-16 and <=1.458e-16 respectively. The following are reaggregations of existing full-weight results, not a new independent biological fit.

## Native reference-transfer comparisons
PR243 fixed annual3 PC and photographed-month3 conditional frequency, original raw observed distributions. Full high-chroma residual bounds, pp:
|Species|Climate domain|Record|Observer|
|---|---|---|---|
|CA|annual3|[1.4054,2.4285]|[1.6192,2.6332]|
|CA|flowering3|[3.1272,3.9918]|[2.8578,3.6965]|
|CV|annual3|[4.1308,9.4831]|[3.6345,9.0534]|
|CV|flowering3|[5.7137,6.9262]|[5.3116,6.5226]|

PR243 equal-region native-calibrated high-chroma residual bound (introduced minus native leave-region-out):
|Species|Climate|Record, pp|Observer, pp|Both-full-weight positive direct regional residual introduced/native|
|---|---|---|---|---|
|CA|annual3|[-1.4835,4.4418]|[-.0076,5.4911]|23/50 vs 8/40|
|CA|flowering3|[1.5071,3.2200]|[2.4234,4.1140]|33/50 vs 11/40|
|CV|annual3|[1.5618,8.0253]|[1.5453,8.2847]|49/74 vs 12/37|
|CV|flowering3|[3.2686,5.5339]|[2.9069,5.3358]|47/74 vs 14/37|

Both-full-weight counts from direct region residual lower endpoints >1e-8, not counts of calibrated region-specific effects or independent invasion tests. Depth16 native-calibrated high-chroma intervals include zero in both domains/species; retain contrary finite-depth result. Missing-support bounds are not sampling CIs and native region controls are not climate/geography/ancestry matched. PR248 split-observer low-tail results remain partial, no universal all-endpoint robustness.

PR258 direct original BIO15 conditional reference, PC3-derived common availability, all four full-weight settings: CA high-chroma residual bounds +.009769 to+.014954; CV+.078850 to+.085928. Fixed-weight CAL deletion CV+.063217 to+.072778. Raw BIO15 high-chroma residual also positive both species, CV+.079201 to+.081859. All adjusted and raw conditions remain in source. These are distinct reference measures, not an estimate of the increment from adding predictors: PR243 annual3/month3 use smoothed observed raw climate density; PR258 BIO15 uses physical original variable with D1 masses (or raw sensitivity). Neither is R2 multivariate regional partial slope or an ancestral response.

## Why the next analysis is distinct
PR227 previously found essentially no valid strict five-axis common strata at fixed observer/geographic independence and residual-balance gates. PR224 also had severe support failure. Do not relax either or claim that finer coarsening establishes actual equivalent climate. PR259 evaluates a separate explicitly finite-bin estimand using original all-record distributions and bounds on unsupported target mass. In the categorical five-variable background measure, unshared available climate bins have zero adjustment weight; report retained occurrence and background mass rather than hide support loss. Original D1 weights and raw reference kept. Primary quintiles, coarser nested sensitivity, support proxies (20 records/10 observers) and all 5 climate representations fixed in bdbbdb81. Full joint-27 TV bound uses simplex completion of missing mass; no claim of individual exact matching, nonlinear model quality, confidence intervals or causal effect. PR259 code2770ef1f, workflow78159c9d. Run48581800014 entered dependency setup; no empirical full-five-axis output available at checkpoint. No Part I, main, original estimators or manuscript changes. No repeated raw workflow beyond this distinct test.
