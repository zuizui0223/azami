# Rank-first JTNM — implementation and verified synthetic checkpoint (2026-12-11 JST)

Continuation of completed conditional rank-after-smoothing results 76e7908 and smoothing-order counterexample 2b4693c. S2 only; original annual BIO15, equal record weights and three original probability measures. No external plant analysis, Part I/S1, new prediction/model search or manuscript/main changes. Actual prior rank ZIP16485368662 reopened locally, SHA256 6e011502705672b190d88f5e89b05e638401026b4c3eb6f52641f482d980eddb, both CRCs pass, COMPLETE161089 observations, six rows. Prior conditional rank TVs .027445549/.031367717/.031672696 CA, .027451804/.033905056/.033455290 CV (raw/200km/full). Those remain the original-coordinate-smoothed checkerboard estimates.

## Fixed new method
[Design ccdb306f](https://github.com/zuizui0223/azami/blob/ccdb306fef601e0fe1fbcd7623b4ecbe2a71469a/analysis/v5/JTNM_CONTINUOUS_BIO15_RANK_FIRST_DESIGN_20261211.md). Rank-first weighted empirical checkerboard projection of each climate-conditional record distribution, with exact interval splitting for ties, 32 uniform quadrature cells per rank axis, reflected rank-space Gaussian h=.10. These are fixed methodological choices, not optimized biological parameters. For a fair smoothing-order comparison, the original-coordinate-smoothed conditional KDE is separately projected to the identical rank grid and then smoothed identically. This comparator differs from the earlier exact unsmoothed-checkerboard rank TV. Climate h=.5/step=.25 unchanged. Use all common climate mass and fixed ESS20 sensitivity. No observer/month balance. Four independent equal-depth empirical resampling replicates of 512 draws per arm/slice compare N-I vs N-N and I-I. This is conditional empirical resampling, not biological significance, population CIs, or correction of full-record estimates.

Efficient exact rectangle difference-array projection requires at most64 weighted bincounts independent of rank-interval span. Local rank_first_core.py SHA256 0c33f28e6bf30680c45ce320bdeb2f4ff3ddf4b7aa2653803a23cb55f58b2d41, 6840 bytes, Git blob a0399285928f59a1960032db81a4c1acec72a9dc verified against committed module bb5ab10e. Forty random tied, unequal-weight fixtures tested against independently evaluated direct tensor deposition and strictly monotone scale transformations, maximum error6.5803e-15. Factorized, parity, all-tied and extreme weight fixtures pass. Opposite parity law: exact joint TV1 before common rank smoothing, pair TVs0; after smoothing joint .604961024616663, pair TVs0. Same-seed resampling byte-exact in test. selftest.json SHA256 565ebd0fda9ef3f688c5a4e23da6e03dd0dae609972f014f76e12f656ff16fa4.

## Actual synthetic comparison using the SAME numerical estimators
Fixed 5000 latent Gaussian observations, population pair correlations .5, identical latent sample transformed by multiplication s on each trait. Both arms have identical empirical rank structure by construction. Use original .25 step/.5 h/truncate4 multilinear-deposited KDE for smooth-first, then identical 32-grid/h=.10 rank smoothing for both estimators. These values are distinct from prior analytic Gaussian-convolution illustration.
|SD multiplier|Rank-first joint TV|Smooth-first same-rank joint TV|
|---:|---:|---:|
|.5|0|.08271846883001674|
|.8|0|.023661988956805158|
|1|0|0|
|1.2|0|.01592503606182823|
|2|0|.04539282622670982|

Local executed validate_smoothing_order.py SHA256 68cc547bec0a726fba86c0f08d3c6667f8030e5e8126efca27461dd1760d9c9e; synthetic_smoothing_order.csv SHA256 3720ad1f8f27d4d4c07de456768161a481d11b7c140ac51924054e8b0a51defc. All five rank-first TVs exactly0. This controlled example demonstrates removal of strictly monotone marginal scaling differences when the same latent ranks are used; not a calibration threshold or claim that biological dependence is unchanged in Cirsium. Rank smoothing, measurement errors/ties, finite samples and source history still matter.

## Empirical execution
Runner 7f891308, workflow32e2fa0a. [Run48710770759](https://github.com/zuizui0223/azami/actions/runs/48710770759), job149733206270. Dependencies and source-free projection/invariance/depth and original-coordinate slice replay tests SUCCESS. Original authorized source restoration in progress at latest checkpoint; empirical output not yet available. Existing successful authorization contract and cleanup unchanged, stop on refusal. No claims of focal rank-first effects, native-control excess or biological coupling before output verification. No duplicate workflow.
