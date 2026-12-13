# JTNM stage 6 — regional direction spectrum (2026-12-13)

Original S2 restoration remains blocked (HTTP403); no alternate credentials, new attempt or raw fit. Source-free simulations plus existing PR277 aggregate component-specific partial slopes. Part I, main, locked R3/R4 and manuscript unchanged.

## Estimands and correction
For normalized site weights w_g and vector b_g, define m=sum(w_g b_g), Q=sum(w_g ||b_g||²), M=||m||², H=sum(w_g ||b_g-m||²). Exactly Q=M+H. H/Q includes magnitude and direction variation, not purely cancellation. S=sum(w_g b_g b_gᵀ), trace(S)=Q; axial eigenvectors have no intrinsic sign. Scalar signed cancellation is 1-|sum(w_g b_g)|/sum(w_g |b_g|). Retain weights and zero-denominator gates. 

Squared estimates are upward biased even at zero association. Two equal-depth independent panels a,b give Qx=sum(w_g a_g·b_g), Mx=(sum(w_g a_g))·(sum(w_g b_g)), Hx=sum(w_g(a_g-mean_a)·(b_g-mean_b)). Qx=Mx+Hx exactly. Conditional independence of whole panels and equal expected signatures yield finite-depth target energies, not latent copulas. Negative cross estimates and indefinite symmetrized cross moment matrices are retained; no clipping or unjustified ratios. No spatial confidence intervals.

## Calibration
7 fixed scenarios × 3 site counts (12/32/64) × 2 panel depths (8/32 iid observations) × 200 = 8,400 datasets; 33,600 linear/enriched × naive/split rows and 168 cells. Three environment and three trait variables, existing 9/81 rank features. Gaussian aligned rho=.65, opposed ±.65, switched axes with balanced signs, mixed strengths, independence, shared panel noise, residual AR1=.85 between sites within each independent panel. Shared-panel noise correlation .7 uses common observation-specific latent noise, not real error estimates. Finite-depth target approximated with 20,000 independent panels per type/depth; zero under independence is exact.

| 32 sites, 32 per panel, linear | Naive Q | Split Q | Split M | Split H |
|---|---:|---:|---:|---:|
| Independent | .144924 | .000237 | -.000187 | .000423 |
| Aligned | 1.253294 | 1.135229 | 1.134114 | .001115 |
| Opposed | 1.249710 | 1.131033 | .000024 | 1.131009 |
| Axis rewire | 1.256109 | 1.139024 | .000177 | 1.138846 |
| Mixed strength | .697343 | .564627 | .282535 | .282092 |
| Shared panel noise | .208097 | .127354 | .003664 | .123689 |
| Spatial residual | .143742 | -.000279 | .000043 | -.000323 |

All six independent-null mean Q biases naive .142159–.623693 linear, 1.265501–4.829421 enriched; split -.009650–.001006 and -.008398–.013010. Shared-panel noise invalidates correction. Residual spatial dependence increases RMSE (linear .015972 independent vs .026583 spatial at 32×32); spatial inference unresolved. At n32 the approximated reference linear leading axial share .999994 opposed vs .500462 rewire despite near-identical Q and near-zero M. Reference spectrum only, not a validated noisy eigen-estimator. Enriched even features need not cancel for sign reversal.

## Empirical checkpoint
Actual PR277 artifact16599944000 SHA256 cfbf51f619d6ed1c0ae36764a01cca6b74b7885e8758046f37297446405d0570, 9 CRCs pass. All912 partial regression rows joined to 38 geographic component descriptors. 1140 signed mean coefficient entries, 288 vector and1080 scalar summaries over original 250/500/1000km definitions, record/observer fitted weights, equal/record-count/observer-count component weights. 282 joint leave-one-out rows, including72 exact baseline replays. Separate component regression slopes, not pooled FE or new empirical rank estimators. No standard errors for these component coefficients in the aggregate; magnitudes can be noise/collinearity-sensitive.

CV introduced 500km record fit, equal components, K6: chroma–RSDS 3+/3−, signed mean+.002586, mean absolute .022562, cancellation .885384; angle–BIO4 .693579 (2+/4−); outline–BIO4 .504857; chroma–BIO12 .492639; chroma–BIO15 .119243 (1+/5−); outline–RSDS zero (0+/6−). Across 3 grains and both fitted weights, angle–BIO4 cancellation .611900–.693579, outline–RSDS uniformly negative; chroma–RSDS .820146–.885384 record but .158625–.252054 observer, not robust magnitude. Joint15 Q2.162384/M.316940/H1.845444 (H/Q .853430); leave-one-out H/Q .773233–.883812. Two smaller components dominate uncorrected Q; CV native has only one supported component at 500km, no range heterogeneity difference established. All signed estimates retained, no statistical or causal claims.

## Audit
104 algebra/monotone invariance checks. Independently regrouped all33600 rows/168 cells plus72 empirical joint replays; max discrepancy2.220446049250313e-15. Initial unbatched run exceeded execution limit; reran full fixed design with batched energy calculation (no per-replicate eigen calculation; axes only on reference/empirical moments). No full replay claimed. Local source SHA256 0ff9f874e97b22d8b6a8575a5274dbd6db2a9501587fe7fd388e9fa27995183d, audit fff36c7069ef47aafc32fa8918896201e0238f26e21c6e11bb1eec6c0c506051, summary 8fb4da324c1e254cc0453f62c6e04d3c927287521654468e4d598dba4c272916. Companion ZIP f0d43b1d535a6a8c954e9fed492293387e516c45f3635a8851fb24faaf4df1b1, 14 CRC-verified members (source, audit, receipts, results, original aggregate). Run OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python jtnm_direction_spectrum_20261213.py OUTPUT_DIR azami-16599944000.zip; python jtnm_direction_spectrum_audit_20261213.py OUTPUT_DIR. No new workflow.

Next scientific gate: actual disjoint observer panels with shared location/measurement structure audited, cross-panel and residual spatial covariance, then authorized S2 local rank spectrum. Do not convert descriptive coefficient dispersion to biological response heterogeneity or pursue arbitrary new predictors.