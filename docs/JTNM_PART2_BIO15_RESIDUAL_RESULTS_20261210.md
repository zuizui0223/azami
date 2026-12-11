# Part II — BIO15 dispersion beyond the native climate relationship
2026-12-10. Part II only. Frozen retrospective diagnostic a820e12c; original PR255 and PR184 aggregate sources, no new protected restoration. The exact locally executed Python file and repository blob match 67dc068d702393b6e832ec64b1d6e2baa13ad056 (commit 4342ba69453a613acca1f8d595e14e5711128374).

## Verification
Actual PR255 ZIP SHA256 4aa3992e0f36a28879fa396840e7980b967a8278f17ff5734e1deee15a802c5c and PR184 ZIP SHA256 d22758b96e7dd4102092671eb1ecd0aa35339bc0082a52a9628e322a202fb0dc, all CRCs pass. Reconstructed 3968 paired covariance matrices from 59520 rows (161089 original observations, receipt COMPLETE), verified PSD, signed deltas, all geographic sums (maximum matrix replay discrepancy 1.240785e-12), common-state weights, and linear functional identities. 32 projection fits, 512 state-summary rows, 12 older direction-profile rows. Source-free known-change, changed coefficient, collinear cases pass. All four predictor ranks 4; reference condition numbers 11.98–19.69, target 6.48–19.98. The analysis is an aggregate second-moment transformation, not an independent biological replication or raw fit.

## 1. Fixed native projection
Let Y be native-standardized BIO15 and X the four other standardized climate variables. Fit b_N=Sigma_N,XX^+ Sigma_N,XY on the reference common-phenotype weighted within-state covariance, total geography. Use the same b_N across both ranges and every state/component in that specification. Z=Y-b_N'X. Then Var(Y)=Var(b_N'X)+Var(Z)+2Cov(b_N'X,Z). Reference summary cross term zero. No causal adjustment or nonlinear independence implied. The common-availability weights remain derived from PC3.
|Species|Setting|reference residual variance|target fixed-reference residual variance|delta residual|delta projected variance|delta cross term|
|---|---|---:|---:|---:|---:|---:|
|CA|200km record|.616549|3.219325|2.602776|-.028405|-.731356|
|CV|200km record|.900260|5.246059|4.345799|-.017111|+.642877|
All four adjusted settings: residual variance ratios CA 4.294–5.222, CV 5.569–6.454; fixed residual increments CA 2.451712–2.642688, CV 4.010455–4.819599. All 27 hard joint states in each setting have positive total residual variance difference and positive intermediate-geography residual variance difference, 108/108 in each species for both. Between TDWG3 within TDWG1 accounts for 87.20–95.91% CA and 90.84–93.07% CV of the positive mean fixed-reference residual increment (arithmetic signed decomposition). Within TDWG3 residual positive for 26/27 CA and 25–26/27 CV; unlike earlier multivariate PC3 dispersion, this specific residual does not generally contract locally. Reference observer splits have fixed residual deltas .05232–.06820 CA and -.03565 to-.01767 CV after availability adjustment. Shared observations and imperfect availability limit inference.

## 2. Allow a different optimal linear relationship in each range
For the reference and target total common-phenotype covariance, separately compute the optimum b_r. The cross term is zero within each arm; delta BIO15 variance = delta optimal projected variance + delta optimal residual variance. Different coefficients mean the residuals are not the same fixed climate axis. Exact target fixed-reference excess residual above target optimum = (b_N-b_I)'Sigma_I,XX(b_N-b_I), nonnegative, a squared projection discrepancy rather than a causal effect.
|Species|Setting|delta total BIO15|delta own-optimal residual|delta own-optimal projected variance|target projection discrepancy|
|---|---|---:|---:|---:|---:|---:|
|CA|200km record|1.843014|1.581697|.261318|1.021079|
|CV|200km record|4.971565|1.540876|3.430689|2.804923|
Across all four adjusted settings CA optimal residual increment 1.348121–1.581697 (79.13–85.82% of delta BIO15); CV 1.348524–1.540876 (24.56–30.99%). Projected variance increments CA .261318–.375492, CV 3.419391–4.141530. Thus the two species share larger linearly unexplained seasonality dispersion in native-standardized units, even allowing arm-specific linear relationships. CV has much greater increase in the component linearly associated with other climate variables, whereas CA has little; this helps characterize the difference in climate covariance structure, not a statistical test of species differences. Species scales differ, so residual deltas cannot establish equality. Raw diagnostic also positive for both, with different magnitudes. Fixed-reference versus own-optimal comparisons must remain distinct.

## 3. Signed direction and floral frequency: older independent estimand
PR184 local paired cell medians (earlier cohort; 30 CA pairs/9 blocks, 146 CV pairs/14 blocks), actual archived counts/profiles/tails and pair-weighted aggregate identities checked. CA all-pair average analogous/novel BIO15 47.558333/51.618333, +4.06; CV 45.281164/55.794521, +10.513356. For CV all five direction groups:
|Original PC displacement class|pairs|BIO15 mean difference|lower chroma frequency pp|upper chroma frequency pp|
|---|---:|---:|---:|---:|
|PC1 negative|23|+5.976087|-5.938217|-6.701060|
|PC1 positive|35|+6.320000|-12.365427|+9.223892|
|PC2 negative|67|+16.473134|-9.834026|+7.881690|
|PC2 positive|7|-5.828571|-1.577349|+12.328338|
|mixed|14|+8.100000|-9.400914|-18.533153|
Four groups containing 139/146 pairs have a positive group-mean BIO15 difference; this is not a count of individual positive pairs. The negative low-chroma difference in all five groups is consistent with lower-tail redistribution not confined to higher seasonality; high chroma is mixed. CA two reported directions cover 26/30 pairs; suppressed group values retained as missing. No individual-level BIO15 effect, causal selection, significance, equivalence, or universal response; no old Holm directional test passed. The local PC definitions are historical and not necessarily PR255 PCA axes. Do not equate these results with current common-availability matched distributions.
**Identification limit:** PR255 exports covariance, not means or tail masses. A location shift or reflection can preserve every covariance in this audit, so high-versus-low-side broadening in the current D1-adjusted cohort is not determined by these results. Need authorized aggregate means and fixed native BIO15 q20/q80 lower/upper mass by hard state and range, on the original weights; then localize regional components and trait frequencies within those climate categories. No replacement with a normal-tail assumption or arbitrary donor mixtures. Original v0.3 access refusal remains; no permission changes or alternate source restoration. No main, manuscript, or Part I changes.
Reproduce: python analysis/v5/jtnm_bio15_residual.py --source PR255_ZIP --older PR184_ZIP --out OUTPUT_DIR.
