# Part II — geography sensitivity of the BIO4 floral sorting association
2026-12-11 JST. Original PR261 artifact 16478985002 SHA256 9c0b2d929c5ec24ee27ce5a1a360ac006795bc410e621f33661b69afaa7e460c; all seven ZIP CRCs pass. All 402 regional vectors (201 regions, both weights, original 161089 source records). Local fixed design before new outcomes. 3456 coefficient rows,28944 regional omission rows,192 covariance decompositions; all 1152 original signed-five coefficients replay within 7.078e-16. First unvectorized regional-deletion loop timed out; vectorized design reuse completed unchanged estimator. No new raw access for this diagnostic.
 
## C. vulgare continuous mean-chroma, BIO4 coefficient
| Geography | Record | Observer |
|---|---:|---:|
| All 74 introduced regions | .084002 | .083324 |
| Continent fixed effects, 73 introduced | .072232 | .058370 |
| North America, 57 introduced | .170833 | .162929 |
| All 37 native leave-region-out | -.095564 | -.106724 |
| Continent fixed effects, 37 native | -.095503 | -.104485 |
| Europe, 30 native | -.058341 | -.067854 |
NA pointwise HC3 intervals [.074308,.267359]/[.057211,.268646]; single-region deletion range .150670-.195975/.139175-.188741. Within-continent all-introduced intervals [-.035009,.179472]/[-.060326,.177066]; singleton omitted, no worldwide uniform within-continent effect. European native pointwise intervals include zero. NA high-chroma frequency slope +.049533/+.047223, intervals [.006537,.092529]/[.002085,.092360]; loglinear high-low half-log slope +.174984/+.195262, intervals [.008599,.341368]/[.014130,.376395]. These are retrospective regional conditional diagnostics, not independent matched populations or multiplicity-corrected results.
 
## FWL decomposition
After four other annual predictors, signed-five mean-chroma slope partitions record .046966 within +.037036 between continent=.084002; observer .040074+.043250=.083324. Within contributions 55.9%/48.1% of the signed numerator divided by original residual BIO4 sum of squares. Distinguish from simultaneous continent adjustment; not causal contribution. Residual BIO4 within-continent variance fraction ~.574 both weights. Positive association not wholly between continents, but geographic heterogeneity remains.
 
## Reproducibility / fixed follow-up
Local executed geography.py SHA256 eecf699fe1dcfcd5961560aaa82031e84e9768f8e9cdbbb77b33fe44b06e30ab, design ae296fe106a232845eb72581c44c2cdade680af50a67aa5fd02c3071d8d96f61, result aa6efde15a690855a239c39ce1cb9726ff34b94b29b6cbba1747b2487828b86a. All endpoints, omissions, source archives and script supplied in azami_part2_thermal_geography_verified.zip, SHA256 5b8fa5baf37118fbcb73a6b80761f62d2cac5ad5f8cd16e61d4da3ac5c9613d9; nine CRCs pass. This file records local results and provenance, not the executable ZIP itself.
New separate targeted thermal source workflow [48697213034](https://github.com/zuizui0223/azami/actions/runs/48697213034), commit 8efca196, source-free synthetic tests passed; original-source restoration in progress at inspection. PR146 original CHELSA BIO05/06 receipt verified, exact archived source hashes fixed, no new arbitrary variable search. No empirical warm/cold result claimed before verified successful output. No main, manuscript or Part I changes.
