# Part II — categorical phenotype redistribution after accounting for climatic composition
2026-12-10. Author-directed Part II continuation. Original PR243 actual ZIP16386221015 SHA256 a1abe903f072fad54748e1b3ff971c64a83d937b6745fbe13f2887b872699ec3 and six CRCs verified. Frozen design 41adefad, executed local module exact Git blob 5b1aa7a67059cadc3ddd4796766afb5590bd528a, commit 857bffe8. All 123840 original draws ingested, 46440 component draws,15480 paired group draws,23220 consolidated component rows,7740 group rows,360 summary rows,72 native-reference calibration rows. Source represents 161089 original observations /215 groups. Initial supported_full column-name mismatch corrected to supported_full_mass before successful execution; no changed estimator. All probability, mass and component identities pass, 30 independent simplex LP checks and source-free cancellation/zero-mass tests pass. ZIP output jtnm-part2-categorical-redistribution.zip SHA256 4ee0948b1de342f4089fe9cb1b471af94b64e167911685ebe56a62662c626cd0, all eight members CRC pass. No raw-data fit, new access, hypothesis threshold tuning, or main/manuscript changes.

## 1. Estimand
For each fixed single-trait low/middle/high partition, target actual categorical mass vector a on full, shared or excess climate component of mass M, native conditional reference supported contributions L, and unsupported mass u=M-sum(L): all possible reference categorical compositions form L+u*simplex. Thus minimal TV=sum max(L_i-a_i,0) and maximal TV attained at one of three simplex vertices. Exact per-component missing-mass bounds under the fixed estimated pooled-native conditional relationship, not sampling intervals. Sum of separate shared/excess minima is a valid lower bound for the joint (trait category, climate component) residual; may not be sharp jointly because missing cells couple the two allocations. Shared climate marginal identical by construction in PR241/243; shared composition contrasts not driven by differing climate weights within that common mass. Observed joint TV - observed marginal trait TV quantifies aggregation cancellation, not causal contribution. Climate-only transport interval cannot identify source ancestry, selection or historical environmental response. Annual3 full record primary, full observer sensitivity, retain all original domains, floors and depth16 draws. Numerical-positive floor is sensitivity, not proof of meaningful support.

## 2. Whole-range categorical frequencies and remaining differences
Primary annual3 represented floor, full record weighting. TV distance in probability units; residual interval is target vs possible transported native categorical distributions. 
|Species|trait|observed full TV|shared normalized observed TV|excess normalized observed TV|full residual min-max|joint residual min-max|
|---|---|---:|---:|---:|---:|---:|---:|
|CA|angle|.034325|.031142|.036929|.026230-.036460|.026230-.036460|
|CA|chroma|.010190|.021044|.009196|.014054-.024285|.014054-.024285|
|CA|outline|.023299|.023439|.023253|.012490-.022720|.012490-.022720|
|CV|angle|.004801|.012682|.006418|0-.050794|.004519-.057083|
|CV|chroma|.058079|.082232|.048462|.041308-.094831|.041308-.094831|
|CV|outline|.005586|.011971|.005047|0-.044595|.004294-.051864|
CA chroma observer full observed TV .001899, full residual .018284-.028424; 80.039% of observed joint TV cancels when components aggregate (record 16.021%, not robust numerical magnitude). CV angle and outline full residual can be zero under represented floor; joint lower bound positive in both weights, but small and not inferential. CV chroma full residual observer .036345-.090534. All three categories considered together rather than cherry-picked tail endpoints. Note 3-category TV is maximum absolute single-category difference for normalized 3-state distributions; it does not estimate multivariate joint trait composition.

CV high-chroma (strict native q80) frequency, annual3:
|weight|component|native|target|native conditional transport range|
|---|---|---:|---:|---:|
|record|full|.199902|.257980|.163149-.216672|
|record|shared|.196483|.278714|.196303-.197456|
|record|excess|.202002|.245247|.142789-.228473|
|observer|full|.229506|.278942|.188408-.242597|
|observer|shared|.226463|.300351|.226216-.227602|
|observer|excess|.231371|.265819|.165232-.251789|
High chroma observed increase larger in shared than excess, both weights. CA high chroma also exceeds pooled-native conditional full and each component reference upper bound in both weights; CA observer overall high frequency hardly changes (.210876 to .212374) because the climate reference would imply lower frequency. Do not equate conditional residual with adaptation or conclude that the niche shift was caused by chroma. Both species have broad previously measured phenotype sharing; this is redistribution of the single-trait frequency within repertoire, not a new morph.

## 3. Regional reference comparison
Original CA 50 introduced/40 native TDWG3; CV 74/37. Equal-region averages of draw-consolidated residual distances. Subtract native control mean interval conservatively (introduced lower minus native upper, introduced upper minus native lower); no matched regions or independent invasion events. Primary annual3 represented floor:
|Species|trait|record full contrast|observer full contrast|
|---|---|---|---|
|CA|angle|[-.022836,.035475]|[-.015789,.038397]|
|CA|chroma|[-.024514,.031712]|[-.028186,.024396]|
|CA|outline|[-.021884,.031355]|[-.014826,.033951]|
|CV|angle|[-.013863,.047172]|[-.023967,.038984]|
|CV|chroma|[.013154,.072664]|[.002381,.064495]|
|CV|outline|[-.009653,.050271]|[-.012780,.051167]|
CV chroma joint contrast [.012458,.071907] record/[.001871,.063906] observer. Across 8 full-weight combinations (both original climate representations and density floors), CV chroma positive lower contrast in 8/8 for both full and joint distances. Other traits not uniformly positive (CA angle/chroma/outline full 6/4/6; CV angle/outline 1/5). Depth16 primary annual CV chroma full contrast [-.163546,.278011], joint [-.168080,.271502]; unresolved. Full-weight primary CV chroma regional mean full lower/upper .08209/.13211 record, .07188/.12362 observer; native .05945/.06894, .05912/.06950. Both-weight full positive bounds 64/74 CV chroma vs37/37 native; joint positive 74/74 vs37/37, so mere positivity is not unique to introduction. These are retrospective mathematical bounds comparing fitted distributions, not CIs, calibrated hypothesis tests or proof of causal introduction effect. Native and introduced rosters differ. All 72 calibration rows retained; no favorable specification selection.

## 4. Interpretation and next gate
Part II now separates broad phenotype-conserving niche reorganization (PR246 v0.2 and geometric/anchor audits) from selective-in-the-descriptive-sense changes in frequencies within that repertoire. CV chroma shows particularly consistent departure from a fixed pooled-native climate-conditional composition, including shared climate. Alternative founder/source histories, unmeasured traits, photo measurement, sampling, population structure and phenology remain. PR249 already showed broad arbitrary donor conditional envelopes compatible with calibrated signed contrasts; this new pooled-native result is not an exclusion of those alternatives. The direct common-availability hard-state v0.3 still lacks authorized source access (HTTP403); no attempt to escalate, bypass or claim empirical completion. No further repetitive aggregate scans needed to establish the core description; next distinct question is whether frequency changes remain after a justified source-history comparison and availability correction on the same trait-state estimand. S1/main/manuscript untouched.
Reproduce: python analysis/v5/jtnm_categorical_redistribution.py --source ORIGINAL_PR243_ZIP --out OUTPUT_DIR.
