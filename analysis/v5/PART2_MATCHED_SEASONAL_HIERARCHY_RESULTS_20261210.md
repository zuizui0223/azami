# Repaired matched S2 hierarchy — completed
Run [48495825216](https://github.com/zuizui0223/azami/actions/runs/48495825216), both jobs SUCCESS. Actual ZIPs 16376248714 (CA) SHA256 b1000af28cfce811be539e3c121d89b39a0fe71b393d4d3a658b322735c0a9b5 and 16377143283 (CV) SHA256 d2e819a93d8c43c7a4f6c8ac221df2ba35c5a0e98682430fe126b7d2081ed475 match API and all seven members per ZIP pass CRC. S1 archive16376480521 and original CV archive16376362710 likewise checked. All 161089 original S2 complete records retained; S1 scales match receipt. Both species all 16 point numerical gates pass, no reported bootstrap numerical failure or zero-mass draw. Repaired CV matched all 864 slope,480 variance,384 heldout score rows by unique keys; maximum point discrepancies 1.64e-11,1.37e-12,7.57e-13 respectively; all interval discrepancies <=1.11e-9. No model or support changes.
## Native-to-introduced centered within-cell prediction
Annual minus observed-month squared error, chroma marginal of fixed joint model:
| Species | grain/weight | gain | pointwise conditional 95% interval |
|---|---|---:|---|
| CA | 1 record | .005943 | [.001635,.010616] |
| CA | 1 observer | .002364 | [.000428,.004549] |
| CA | 5 record | .006912 | [.001927,.012047] |
| CA | 5 observer | .001522 | [-.001344,.005445] |
| CV | 1 record | -.000459 | [-.011631,.012092] |
| CV | 1 observer | .018945 | [.002875,.038390] |
| CV | 5 record | .031039 | [.008144,.060763] |
| CV | 5 observer | .044159 | [.016348,.076442] |
Same target support across both weights/grains per species (CA40520/11 blocks; CV43968/21 blocks). Six of eight pointwise intervals positive, not independent replications or multiplicity-adjusted. CA joint intervals all include zero; CV 1-degree joint uncertain and 5-degree positive vs annual, not robust gain over nuisance. Angle monthly-minus-annual gains negative in all eight point estimates, several conditional intervals exclude zero.
## Common coefficient scale is not evidence for a common causal mechanism
1-degree record within-cell seasonal Tmax-deviation/chroma: S1 +.234986, CA native +.369486 [-.086583,.566239], introduced +.033363 [-.216322,.266081]; CV native +.214261 [-.293580,.481244], introduced +.542476 [.026390,.831810]. Both species direct native–introduced contrasts uncertain. Rain-deviation/angle S1 +.212019, CA native -.034623 [-.106868,.062573], introduced -.099801 [-.151896,.000854]; CV native -.079563 [-.255711,.024439], introduced -.085721 [-.140184,.012333]. S1 versus S2 not an independent comparative contrast, no formal species difference test.
## Author question: why two geographic cells?
1 and 5 degrees were pre-fixed primary/sensitivity grains inherited from prior Part I; identical observations are not split into independent groups. The within-cell estimator subtracts weighted cell means but does not replace raw observations by medians. It conditions on coarse spatial units, not identical sites. The 5-degree cell can contain large residual geography, and CV improvement concentrated at that grain is not unambiguous seasonal evidence. Do not elevate a favorable 5-degree result to primary or describe six intervals as independent replications. For a future actual-weather or seasonal-response analysis prefer original point coordinates, continuous spatial adjustment, same-site/month anomaly contrasts when supported, with geographic blocks retained for dependence/holdout only. No new grid sizes or model search. Climate raster support is a separate issue. All original files preserved; no new model fit or change to main/manuscript in this reporting step.