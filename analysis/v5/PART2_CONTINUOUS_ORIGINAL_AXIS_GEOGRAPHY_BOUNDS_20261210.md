# Continuous original climate axes: deterministic geographic bounds

2026-12-10. Verified existing aggregate archives, no new raw-data access or phenotype classification.
- Continuous B artifact 16362914964: SHA256 73d9c9b1bf14fc9b680a849d3caa2f531ef8a1a82649720564958d5c7091ffb3; 1568 variance rows.
- PR255 artifact 16408327628: SHA256 4aa3992e0f36a28879fa396840e7980b967a8278f17ff5734e1deee15a802c5c; 59520 covariance rows.
- Both ZIP CRC tests passed. Same 161089 records; raw, record-equal, native-standardized annual five original variables. All seven continuous trait subsets, both species and all five climate variables (70 rows). Unconditional geographic covariance used from PR255; fixed phenotype state estimates not used.

Let X be an original standardized climate coordinate, T its continuous trait KDE quadrature coordinate, R the TDWG3 region (nested in TDWG1). Define V=Var(X), B_T=Var(E[X|T]), B_R=Var(E[X|R]). Under the same empirical distribution, Var(E[X|T,R]) lies between max(B_T,B_R) and V. Therefore G_T=E[Var(E[X|T,R]|T)] lies between max(0,B_R-B_T) and V-B_T. Native/introduction bounds are differenced conservatively, introduced lower minus native upper and introduced upper minus native lower. Totals replayed between both aggregates at 1e-8. These are deterministic bounds, not confidence intervals, and the conditioning distribution is range-specific, not common-phenotype or common-availability standardized.

All-three continuous trait projection:
|Species|Variable|Delta within-trait variance|Lower delta G_T|Upper delta G_T|
|---|---|---:|---:|---:|
|CA|BIO12|0.846551|-0.028246|1.492243|
|CA|BIO1|-0.012135|-0.261988|0.184094|
|CA|BIO4|-0.411975|-0.498074|-0.374950|
|CA|BIO15|1.714875|1.324691|1.935482|
|CA|RSDS|-0.018565|-0.178137|0.204202|
|CV|BIO12|0.606309|-0.395453|1.319622|
|CV|BIO1|0.517343|0.169955|0.756526|
|CV|BIO4|0.585558|0.430904|0.631111|
|CV|BIO15|5.751039|5.245882|6.065446|
|CV|RSDS|0.832604|0.631836|1.007132|

BIO15 positive geographic-increase lower bound for all seven continuous projections in both species: CA 1.324691 to 1.327664; CV 5.245882 to 5.288193. Largest original-variable change in within-trait variance for both species. This establishes robust broadening across geographic climate centroids for precipitation seasonality under the unadjusted empirical distributions; not the cause of density redistribution or proof of adaptation. CV density-breadth covariance still requires direct conditional original-variable curves under the same common trait density and availability weights. No new p-values or causal claims.

Reproducibility: analysis/v5/continuous_original_axis_geography_bounds.py.
