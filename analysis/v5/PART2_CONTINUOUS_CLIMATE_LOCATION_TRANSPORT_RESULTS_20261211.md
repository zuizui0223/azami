# Continuous climate location and forward density transport — verified completion (2026-12-11 JST)

Design 8d49514, code 27b495f7, workflow e86f643d. [Run48580235543](https://github.com/zuizui0223/azami/actions/runs/48580235543) job149271658722 SUCCESS, source restoration, three immutable benchmark replays, numerical checks, private cleanup and aggregate inventory all succeeded. Actual ZIP16422465791 SHA256 f047a23c01fee12c1e91465c95aa367098195091ff867b21d6874405dfd15910 matched API and all five CRCs pass. COMPLETE161089 records,90 summaries,180 missing-mass transport rows,3535 trait curves and3351 climate curves. Independently opened all actual output tables, verified unique keys, signed full/shared/excess probability and mean differences, conditional-vs-marginal TV inequality, both support floors and missing-mass width, all displayed curve coverage/ESS and signed mean identities; maximum numerical discrepancy1.821e-14. Derived 180 residual-versus-baseline comparisons and90 climate mean sign-support summaries. Same original data; no independent biological replication or causal/ancestry inference.

## CV continuous chroma: fixed native conditional trait density transported to introduced climate
Native-scaled annual climate and trait, record weights. Relative density comparisons after PC3 common-availability weights do not constitute 5D background matching. The missing-mass interval is deterministic for the fitted distribution, not a confidence interval. Baseline TV is observed native-vs-introduced marginal chroma difference with no transport. On represented native climate support (density >=1e-4 of peak), transport uses native p(T|X) and introduced p(X); unsupported probability is unrestricted. Every number below is TV as a fraction.

|Background|Climate axis|Baseline TV|Residual lower|Residual upper|Native support of target mass|
|---|---|---:|---:|---:|---:|
|raw|BIO12|.060269|.050282|.051152|.999130|
|raw|BIO1|.060269|.055915|.056981|.998934|
|raw|BIO4|.060269|.067133|.070819|.996314|
|raw|BIO15|.060269|.093157|.093512|.999645|
|raw|RSDS|.060269|.075845|.081415|.994430|
|200km|BIO12|.066941|.063876|.063965|.999911|
|200km|BIO1|.066941|.065648|.065727|.999921|
|200km|BIO4|.066941|.077782|.078975|.998808|
|200km|BIO15|.066941|.087186|.087310|.999876|
|200km|RSDS|.066941|.081744|.082745|.998999|
|full WCVP|BIO12|.065963|.063721|.063839|.999882|
|full WCVP|BIO1|.065963|.064010|.064095|.999916|
|full WCVP|BIO4|.065963|.075598|.076665|.998933|
|full WCVP|BIO15|.065963|.092294|.092487|.999808|
|full WCVP|RSDS|.065963|.082088|.083315|.998773|

Under each adjusted background every single-climate native transport leaves residual lower bound >=95.42% (200km) /96.60% (full WCVP) of observed marginal TV; maximum possible error reduction only4.58%/3.40%. Three axes BIO4/BIO15/RSDS increase residual TV beyond baseline even under best possible missing-mass allocation. Raw BIO12 improves more but at least83.43% of baseline residual remains. This is not a percentage of phenotype change causally explained, nor proof that simultaneous multivariate climate cannot account for it. CA smaller/mixed contrasts and angle/outline different patterns retained.

## CV common climate conditional mean shift and direction
|Climate|Mean climate shift 200km|Chroma mean shift on common climate 200km|Marginal chroma TV after common climate 200km|Positive mean shift lower mass among common climate 200km / full WCVP|
|---|---:|---:|---:|---:|
|BIO12|+.145683|+.158476|.062519|.937405/.942611|
|BIO1|+.213852|+.167207|.065893|.999856/.999889|
|BIO4|+.323416|+.161938|.060908|.716009/.708625|
|BIO15|+.245209|+.159163|.065122|.998404/.998640|
|RSDS|+1.535865|+.172440|.073489|.997509/.997616|

Mean climate shifts native variable SD; chroma means native trait SD. Observed chroma mean shift +.171269 (200km)/+.170945 (full). All displayed BIO1 and BIO15 climate coordinates have positive chroma mean differences in all three settings. The reported lower mass is sum of common smoothed climate mass where both local record ESS>=20 and signed mean shift>1e-8, divided by full common climate mass; upper bound adds undisplayed common mass. Display coverage for all90 pairs >=.99840385. Not confidence bounds; no pointwise significance or within-population repeated measurement. Temperature seasonality has a positive mean contrast on a smaller fraction, preserve that exception. In CV adjusted BIO15, mean climate shift in density-decreasing chroma coordinates +.348076 vs density-increasing +.130572 (200km), +.524972 vs+.284655 (full), compatible with the earlier variance finding but not an individual preference or causal selection. Climate-matched mean difference and observed overall difference use different weighting; do not interpret their ratio as causal mediation.

Both species, all3 scalar traits and all5 single climate axes, all raw/two backgrounds, both floors retained. Existing PR259 evaluates multivariate climate with coarse bins and remains a different estimand; simultaneous continuous climate conditional transport still needed, especially to distinguish insufficient single-axis adjustment from climate-driven joint redistribution. No main, Part I, manuscript, original estimator change.
