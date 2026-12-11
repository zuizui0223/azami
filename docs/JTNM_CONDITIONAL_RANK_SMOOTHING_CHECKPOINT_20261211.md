# Conditional rank dependence — smoothing-order counterexample and checkpoint (2026-12-11 JST)

Continuation of PR255 fixed conditional rank comparison (design1da503a6, implementationa40cc755, workflow0b65aaba). At latest check [run48709256155](https://github.com/zuizui0223/azami/actions/runs/48709256155), job149728118845: synthetic common-rank partition tests, original authorized restoration and immutable BIO15 product benchmark retrieval SUCCESS. Empirical rank comparison in progress, no result artifact yet. No duplicate run or change to the fixed method, permission, source, main, Part I or manuscript.

## Distinct source-independent sensitivity
The checkerboard transform removes marginal differences of the *already smoothed* estimated joint distributions. It does not imply that an identical underlying raw copula survives fixed original-coordinate smoothing when marginal scales differ. This is especially pertinent because earlier direct joint climate/count comparisons found opposite chroma variance differences between the two species. The magnitude below is illustrative, not a correction or estimate for either species.

For X multivariate Gaussian with covariance s^2 R, R a fixed 3x3 correlation matrix with off-diagonal entries .5, all positive s have identical raw copulas. Independent Gaussian convolution of fixed width h=.5 gives covariance s^2 R+h^2 I and pair correlation .5*s^2/(s^2+h^2). The post-convolution copula is that of the resulting standardized Gaussian. Rank-space TV equals TV of these standardized normal laws by the common inverse-normal transform. Integrate with 1,048,576 fixed iid equal-mixture draws per nonidentical condition, bounded integrand |p-q|/(p+q); simultaneous Hoeffding numerical halfwidth .0015894762, not biological uncertainty. These are continuous Gaussian convolutions, NOT the exact finite deposition/truncated lattice in the focal method.

|Relative SD s|Underlying rho|Smoothed rho|Smoothed rank TV vs s=1|Numerical bounds|
|---|---:|---:|---:|---:|
|.5|.5|.250000|.091269|.089680–.092859|
|.8|.5|.359551|.026144|.024555–.027734|
|1|.5|.400000|0|identical|
|1.2|.5|.426036|.017540|.015950–.019129|
|2|.5|.470588|.049200|.047610–.050789|

All five underlying raw copula TVs zero by construction. If the smoothing width scales as h*s in this illustrative Gaussian family, the smoothed rank laws are also exactly equal, verified analytically/numerically. This is not justification for outcome-adaptive bandwidths in the real data. Actual code smoothing_rank_check.py SHA256 dff9706d11fade6aaf54a195cb60802053a365cbb1d231ab6f0771accb4c9365 and actual CSV SHA256 e74ca07516c15aa623cade6fd90c859bc4eb30cb82460a06f6137cf3bd8948b4, five rows, fixed seeds and analytic covariance identity checks. Source-independent executed code/CSV supplied locally.

## Interpretation and stop rule
Keep the original fixed checkerboard comparison when it finishes; distinguish dependence of the specified smoothed distributions from dependence of underlying biological traits. Do not subtract these illustrative values from empirical TVs or treat them as empirical null thresholds. If a further sensitivity is scientifically warranted, a rank-first estimator with common fixed rank-scale resolution, climate-only conditioning weights, and matched finite-sample native reference could separate the original-coordinate smoothing issue. That estimator is not implemented/fitted in this turn, would be a different estimand, and must not be chosen for a favorable result. Previous adverse heldout copula-score evidence retained. No proof of genetics, selection, causal trait interaction, or a pure three-way mechanism. Existing source-history, stage, illumination and five-axis support limits remain. No further source restoration while current run is active.
