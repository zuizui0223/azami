# Angle location-scale / mean-conditioned geographic source envelope: completed
Fixed diagnostic ba98c075 before joint calculation. Original PR234 aggregate 16377071557 (SHA256 02615e39ee78e2e775d924c4cf0e9a2370cae81139a21614944c73bd2bb866a2) verified in local container. All six member CRCs, 7839 regional and 10452 original draw rows, exact 201-region support, target-minus-reference, trace and depth replay identities checked. Executed script commit 0ab828e4, exact Git blob e8b5bde42ee8d0491cdcb501289a997c081e09ef and local SHA256 8e051c5e259b69ce3899aaf5c0fd009706db24fb23bcc519b54dc0ed6c2f8d2e. 24 moment,489 LP,18 count,18 observer-half rows; independent pairwise interpolation and LP primal/objective certificates max error 4.00e-15. Run locally, no new remote raw-data workflow.

## 1. Observed distribution structure, equal region weight
All angles on original native standardized scale. Direct contemporary geographic differences, not PR234's calibrated excess or historical change.
| Species/panel | Weight | Native / introduced low % | Native / introduced middle % | Native / introduced high % | Native / introduced variance | Native / introduced mean |
|---|---|---|---|---|---|---|
| CA all | observer | 19.573/16.631 | 60.649/65.131 | 19.778/18.238 | .995786/.867976 | -.007727/.020881 |
| CA all | record | 19.588/16.589 | 60.817/65.468 | 19.594/17.943 | .985749/.868273 | -.014793/.014332 |
| CA all | depth16 | 20.156/17.313 | 61.211/64.469 | 18.633/18.219 | .966062/.875565 | -.037866/.025021 |
| CV all | observer | 21.837/20.830 | 60.152/59.749 | 18.011/19.421 | .965801/.974588 | -.066103/-.038453 |
| CV all | record | 20.743/20.748 | 60.427/59.904 | 18.830/19.349 | .956680/.976201 | -.034035/-.033195 |
| CV all | depth16 | 21.748/20.460 | 60.895/59.523 | 17.356/20.017 | .935819/.976459 | -.083817/-.024952 |
| CA Europe/NA | observer | 20.453/16.808 | 60.051/65.062 | 19.497/18.131 | 1.003836/.866567 | -.019331/.013990 |
| CA Europe/NA | record | 20.561/16.822 | 60.291/65.313 | 19.148/17.865 | .990693/.867703 | -.026482/.008068 |
| CA Europe/NA | depth16 | 21.336/17.357 | 61.045/64.470 | 17.618/18.173 | .962128/.875091 | -.065581/.021073 |

CA observer Europe/NA total variance decline .137269, within-region .992999→.856152 (decline .136847), between-region .010837→.010415 (decline .000422). Almost all arithmetic reduction lies in within-region observed spread on this TDWG3 scale; not individual or population genetic variance. Under depth16 both within-region mixtures and average per-draw variance decline; high-angle frequency actually increases slightly. CV does not exhibit common contraction. Observer halves compared with original native reference: CA NA middle-positive in both halves 30/46, both negative 0/46; low-negative 30/46, high-negative 16/46. Native Europe middle-positive both halves 8/29, negative 8/29. Different shared reference designs, dependent regions, descriptive only. CA full introduced middle-positive 32/50, negative 0/50; CV 21/74 both positive and 21/74 both negative.

## 2. Can arbitrary contemporary source composition reproduce the angular narrowing?
Mean-conditioned minimum and maximum variance from exact two-moment convex envelope (min/max of raw second moment at matching target mean). No ancestry inference, no climate conditioning, no assumptions of equal donor probability or finite founders. All pooled NA means and variances compatible with Europe29 and all-native40 under every weight. Europe observer interval [.858059,1.168326], observed .866567 (only .008508 above lower bound); record [.831286,1.165804], observed .867703; depth16 [.686285,1.191437], observed .875091. The entire distribution and all tail frequencies need not match even if two moments match.

| Weight | NA below Europe variance envelope /46 | Europe native LOO below /29 | NA below all-native envelope /46 | All-native LOO below /40 |
|---|---:|---:|---:|---:|
| observer |17|3|4|2|
| record |16|5|5|2|
| depth16 |9|3|8|4|

Mean outside Europe source range: NA 1/5/1 and native LOO 2/2/2 observer/record/depth16; all-native NA 1/1/1, native LOO 2/2/2. Above-envelope and within cases retained in CSV. No statistical rejection: LOO source pool smaller, unequal source geography, variable finite precision and unknown historical founders. More apparent narrowing relative to Europe under full weights than equal-depth; sensitivity to extending source geography. No claim that CA angular contraction requires post-introduction selection.

## 3. Disposition
PR245 low-angle deficit and middle-angle excess conditional on photographed-month climate and fixed source priors remain valid descriptive results; this independent moment diagnostic shows pooled variance shrinkage itself is not sufficient evidence of stabilizing selection, and CA/CV patterns differ. Strongest remaining question is whether the joint frequency AND variance contrast persists after common observation protocol (camera/phenology/eligible-head counts, independent same-head checks) and external ancestry information. Existing metadata/readiness work is not validated image geometry. No rescue source-weight fitting or new model. Main, manuscript and original R1–R4 untouched. Reproduce using python analysis/v5/part2_angle_location_scale.py founder-pr234-aggregate.zip --out angle_location_scale_results.
