# First empirical RF driver result — CV observer weighting (2026-12-13)

Run49091221794, CV observer job151007956542 SUCCESS. Actual aggregate16666009202 downloaded and SHA256 80feb0eeb21182a8f3eac472567e8729e1dbbfd6375b824380cada75bd21bbf7 verified; all nine ZIP member CRCs pass. Other three species/weight jobs remain in progress at the last check, no results from them claimed. This checkpoint preserves all 20 RF panels plus M0, not only positive terms.

Independent local aggregate audit azami_rf_driver_audit.py SHA256 4e16ef5532af473c0abfe90eca3daf4dcda514aefecedf3962a2ec6adb2d306f. 63,349 numeric/boolean checks, maximum absolute numerical error7.016609515630989e-14; validates exact source/feature and prior count contracts, all 27-state probability normalization and tails, conditional variance plus conditional-mean variance, four-cell algebra, absolute gap and Brier/MSE gain identities, support/target conservation, and interval ordering. Actual raw fit and bootstrap quantiles not independently rerun. Output effect_summary.csv SHA256 8c13c2d66d27419f71b9838cc3e6a995b953e28f0f320f240bfb49fcc49bada5, receipt.json db0dd70038953de85a572c02614374615c3ac79c87194bbcc2fb913c78c2b911. Original CV native/introduced30560/44077, complete30560/44068, original bilateral22222/19761, new common21456/16500. 399 synchronized union-block draws; all eight folds, zero empty-leaf fallback. Same original observation-median outcomes, not head-level response.

## Thermal candidate for differential response, not complete gap explanation
Fixed common support and original cutoffs. J=(II-IN)-(NI-NN).
| High-chroma model | E_N pp | E_I pp | J pp | full-minus-model J pp [pointwise 95%] |
|---|---:|---:|---:|---:|
| full14 |-.2404|+5.4003|+5.6406|0|
| omit thermal (BIO1/BIO4/previous Tmax) |+.8262|+2.1449|+1.3186|+4.3220 [.6475,6.0239]|
| omit previous Tmax |+.1373|+3.4569|+3.3196|+2.3210 [.2284,3.1713]|
| omit BIO4 |+.2478|+4.4935|+4.2457|+1.3949 [-.1319,2.1578]|
| climate10 | -1.0925 | +6.0174 | +7.1099 | -1.4693 [-2.2348,-.7597] |
Thermal omission attenuates high-tail J by76.6%, and mean-chroma J .228873 -> .058161 (full-minus-omitted .170712 [.017205,.232884]); low-tail J -.028691 -> +.000601 (difference -.029292 [-.039789,-.001554]). Own introduced high-chroma Brier gain full over no-thermal .001573 [.001051,.002515], full over no-previous-Tmax .000773 [.000556,.001926]. Temperature-related predictors are a candidate for source-dependent response within this model universe. No individual BIO4 confirmation, no temperature manipulation or per-feature independent causal attribution. The additional four nonclimatic variables attenuate J vs climate10 and worsen introduced high-chroma Brier by .000319 (climate10-loss minus full-loss -.000319 [-.000766,-.000009]), despite modest point changes in frequency gap.

## Frequency, mean and dispersion must be kept distinct
| endpoint | observed I-N | N-model environmental switch | I-model switch | own models II-NN |
|---|---:|---:|---:|---:|
| high-chroma proportion |+.079298|-.002404|+.054003|+.063077|
| low-chroma proportion |-.036872|-.025685|-.054376|-.042615|
| mean standardized chroma |+.272760|+.024419|+.253293|+.250472|
| variance standardized chroma |+.139639|-.194360|-.013963|+.111072|
Original observed gaps on this support have coarse-block pointwise intervals crossing zero; not a replacement for earlier full-cohort 5-degree same-head evidence. Own-model contrast includes source-range marginal differences (M0 high-tail+.041324, mean+.157488, variance+.072516). It is not native-only explanation. All18 individual/group omission comparisons x4 chroma endpoints have own-residual absolute-gap reduction intervals including zero. Native-residual absolute-gap changes have just two chroma pointwise exceptions: soil omission worsens variance gap by.025909 [.009288,.047341], radiation omission improves variance gap by.029895 [.007507,.050398]; full model still predicts native variance contraction opposite observed point broadening. Thermal variance J difference .085411 [-.043165,.154205] uncertain. Thus no confirmed cause of the observed chroma broadening or robust single-variable closure of actual range gap. Proper predictive gains and interaction attenuation are different metrics. No multiple-testing correction or independent invasion replicate. 

Keep fixed 14-column screen, verify remaining jobs and both weights before extending candidate feature set. The next analysis should test conditional thermal response shapes and signed range contrasts on common thermal/water support, rather than infer a positive temperature slope from a drop-variable result. Main, Part I, manuscript unchanged. No new empirical head fits, new source acquisition or permissions change.
