# V14.4 spatial support for existing R1/R2, especially rainfall–orientation (2026-12-08)

Author scope remains V144_NO_NEW_RESULTS_SCOPE_LOCK_20261208.md. Strengthen interpretation of the four original results by evaluating alternative explanations; no new scientific result, outcome-driven spatial basis selection, or main/manuscript update. Author emphasized annual rainfall–head orientation, not just BIO15–chroma. Previous announcement of manuscript integration superseded by methods refinement.

## R2 nested spatial basis and identifiable variation
Same observer-equal legacy common-head cells, rarefactions, five climate axes, pair eligibility and original standardized signed within-taxon-pair regression as V144_SCOPE_LOCKED_METHODS_RESULTS_20261208.md. Spherical harmonics degrees 0/1/3/6/12, excluding intercept (already centered); fixed bases chosen as scale sensitivity, not fitted spatial covariance/range. For each climate axis j, residualize that predictor against other climate axes (and optional spatial basis) in original weighted design. Schur complement I_j = 1 / (G^{-1})_jj is remaining weighted squared predictor norm; ratio I_j(L)/I_j(0) measures partial predictor variation retained, not Fisher information when errors spatially correlated, nor causal climate contribution. Cross-product I_j*beta_j decomposes exactly into retained and removed cross-product; do not label shared term a causal effect. Verified degree0/1 all 15 coefficients both grains against previous outputs to 1e-9. 150 rows, 10 design diagnostic rows.

Rainfall-angle:
| Grain | Degree | Estimate | Retained partial climate variation |
|---|---:|---:|---:|
|1|0|.094616|1|
|1|1|.098866|.934983|
|1|3|.102117|.892758|
|1|6|.106945|.787584|
|1|12|.051610|.577564|
|5|0|.152545|1|
|5|1|.176034|.864466|
|5|3|.203407|.780494|
|5|6|.323570|.593139|
|5|12|.140815|.239093|
Degree12 rank 152/168 and 150/168, retained singular condition ~8.44e8/5.38e8, diagnostic only; degree6 original basis condition ~1.12e6/1.63e6, QR preconditioning used for uncertainty, no claim of statistical identifiability of individual harmonic coefficients. Rainfall directional association persists; mid-degree estimates increase rather than decrease.

Executed 499 paired crossed taxon/20-degree geographical endpoint multipliers for degrees0/1/3/6. Recompute covariance via exact pair-centered weighted within-endpoint difference identity, fixed nested QR-preconditioned basis (retains spans), shared weights across model variants. All point estimates match earlier harmonic SVD calculations to tolerance 5e-8; all degree0/1 estimates and percentile bounds reproduce previous locked sensitivity to 1e-7. Full 60 coefficient rows per grain retained.
| Grain | Degree | Rain-angle beta [pointwise 95%] | Difference from degree0 [95%] | Partial variation retained |
|---|---:|---|---|---:|
|1|0|.094616 [-.011679,.214945]|0|1|
|1|1|.098866 [-.017034,.224631]|.004250 [-.034697,.051837]|.934983|
|1|3|.102117 [-.018581,.219171]|.007501 [-.057299,.072475]|.892758|
|1|6|.106945 [-.040969,.247003]|.012330 [-.099774,.102548]|.787584|
|5|0|.152545 [-.148000,.409675]|0|1|
|5|1|.176034 [-.160243,.451486]|.023488 [-.086382,.105757]|.864466|
|5|3|.203407 [-.138420,.532828]|.050862 [-.110629,.220388]|.780494|
|5|6|.323570 [-.066420,.596135]|.171025 [-.139149,.397931]|.593139|
All intervals span zero, including direct paired changes; no significance restored or evidence of coefficient strengthening in inferential sense. Conditional multipliers are sensitivity intervals, not calibrated spatial Gaussian field or familywise inference. Positive direction stable over bases and partial rainfall variation still available (degree6 retains 79%/59%), supporting robustness of direction rather than a demonstrated rain adaptation. Original V14.3 pointwise taxon bootstrap intervals were positive; different uncertainty/representation must be explicit. Retain rainfall-angle as existing R2 biological question. Do not choose degree6 because largest coefficient. Photo angle relative to image vertical, annual climate normal not actual rainfall event. 

## R1 spatially structured null pilot
Existing observer-equal all-minus-analogue contrast, identical legacy cells/draws. Within taxon, construct W=exp(-great-circle distance/1000km), zero diagonal. Project out intercept alone or intercept+three spherical coordinates. Eigenbasis of projected symmetric W; independently sign-flip residual eigen-coefficients, same signs across three trait dimensions, independently by taxon. Preserves residual covariance and Moran quadratic cross-product exactly up to numerical tolerance; keep broad fitted trend in fixed trend scenario. Not a general calibrated permutation null: spectral signs may not be exchangeable; shared intertaxon residual fields, spatial heteroskedasticity and observation effects not preserved; W single chosen kernel, not full autocorrelation function. 199 simulations; two-sided tail around simulated mean descriptive pilot only, not manuscript P or multiplicity-adjusted claim.
Within 1° observed .086157; null mean .036719 (mean-only), .043658 (fixed trend); excess .049438/.042499; pilot tails .005/.005. Within 5° observed .212321; null means .089168/.115420; excess .123154/.096901; pilot tails .005/.005. Among all four tails .27–.48 (no general support). Mean-only full Moran I preserved to 2e-15 in spot checks; fixed trend full I not exactly preserved, max spot change .0523/.0961 (residual forms preserved). Do not equate these pilot values to valid type-I controlled spatial tests. Geographic distance matched result remains imprecise, not superseded. Validation of simulated null with known truth needed before claiming spatial-adjusted significance. R3/R4 already locked, unchanged in this spatial-focused step.

## Output
Executed local scripts v144_spatial_information_bridge.py, v144_spatial_null_pilot.py, v144_r2_spatial_basis_uncertainty.py. Aggregate CSVs azami_v144_spatial_information_bridge.csv, azami_v144_spatial_information_support.csv, azami_v144_R1_spatial_null_pilot.csv, azami_v144_R1_spatial_null_diagnostics.csv, azami_v144_R2_spatial_basis_uncertainty_1deg.csv and _5deg.csv. No individual records or private coordinates exported. No new primary inference or manuscript update. Main unchanged. Future method validation must assess null type-I and power under structured climate, residuals, cross-species covariance; not optimize for significance.