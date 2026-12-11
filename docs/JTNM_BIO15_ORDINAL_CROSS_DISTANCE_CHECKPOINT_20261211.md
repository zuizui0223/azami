# Climate-conditioned ordinal signature cross distance — synthetic validation and execution checkpoint (2026-12-11 JST)

Continuation of completed regional rank-first dependence analysis fd36bb6d. Main question is finite-record inflation of regional discrepancies, not new niche prediction, climate tuning or proof of biological coupling. S2 only, no S1/external plant analysis/meta-analysis, new observer/month balancing, main or manuscript changes.

## New estimand and mathematical limitation
Three independent comparator records for a fourth anchor X, s_j=sign(X_j-Y_j,j), ties zero. Four bounded ordinal features (E s1*s2,E s1*s3,E s2*s3,E s1*s2*s3), pair features Spearman rho/3 for continuous marginal laws, fourth a third centered rank moment. This is not full copula TV or a pure three-way interaction. Within each of four fixed partitions into eight distinct original-record groups, two disjoint halves of four roles produce estimates of the conditional reference-target difference d_A,d_B. Report ordinary squared feature discrepancy (d_A^2+d_B^2)/2, signed cross distance d_A*d_B and split disagreement (d_A-d_B)^2/2, exact componentwise identity. Average four components equally. Under independent unbiased halves E cross equals squared true difference, including zero under null. Conditional climate kernel weighting, random denominators, geography, non-independent observations, and finite support can violate these conditions. Do not call this generally unbiased for actual populations. Retain negative results rather than clipping. Different metric from previous TV; no causal or significance inference.

## Verified synthetic execution
Local source-independent core ordinal_crossfit_core.py SHA256 13cf4bb5016664c0c63d84b4c738de86d380edbd04a4b22f81ac25adcf5a5c1c; exact Git blob f0eb16d2779890c39c3d421758b7846bd23ba0f3 verified against committed analysis/v5/jtnm_ordinal_crossfit_core.py 9348478d. Fifty direct/monotone/tied/unequal-weight checks, maximum numeric discrepancy2.220446049250313e-16. Opposite parity fixture third feature difference .25, square .0625; pair signatures zero. Missing-role climate support explicit. Simulation validate_ordinal_crossfit.py SHA256 dea74fea8d485fa92414791dfd350c19d51eab27eb17cb85fbe8d9eca604c5c3, fixed iid Gaussian samples, two scenarios x four depths x400 repetitions =3200, analytical truth from continuous Gaussian Spearman identity. Constant climate weights only; illustrates ideal assumptions, not empirical null calibration.

|Scenario|n per arm|True squared mean signature distance|Ordinary mean|Cross mean|Cross simulation SE|
|---|---:|---:|---:|---:|---:|
|same rho=.5|32|0|.024452457|-.000076675|.000561541|
|same|64|0|.008080737|-.000161376|.000227043|
|same|128|0|.002910473|.000035627|.000079245|
|same|512|0|.000518256|.000029245|.000014413|
|rho .5 vs .2|32|.007070242|.034584484|.006926765|.000883490|
|different|64|.007070242|.015920308|.007146111|.000448398|
|different|128|.007070242|.010323055|.006876512|.000228703|
|different|512|.007070242|.007860942|.007234246|.000106263|

Simulation CSV SHA256 84dc8ccfa12fda680db17b5a5ee3e7d99d6c8b5bfc2db87dac73bb19f2d2c7ab; self-test JSON SHA256 e785c43dec275e8e069b472bf4076560dd1bdf6bfaf94dc2753d6dfaab4bd471. Values are simulation averages, not uncertainty intervals for Cirsium. Negative estimates retained; not a correction of previous rank TV.

## Empirical execution
Fixed design687ec01d, implementation19c1fd77, workflow2d440f44. Original 161089 observations, annual BIO15 h=.5, step=.25, original201 TDWG3 regions, all original223 archived pair assignments across scopes/rules (no rematching). Four balanced partitions; full-native reference partitions shared and held-out native regions excluded in LOO; target partitions separate. Both support measures: all eight roles present in both arms across all four partitions; additionally original conditional ESS>=20 and minimum role ESS>=2 for stable comparison. Prior overlap, original ESS20 mass, records, original regional trait means replay. All unsupported comparisons and negative signed distances retained. Report original depth association, geography, native LOO and matched contrasts; distinct empirical ordinal measure, not evidence of changes in all copula features. Original source authorization and cleanup unchanged, stop on refusal. 

Run https://github.com/zuizui0223/azami/actions/runs/48721690276 job149769375557 started, checkout/setup passed, dependency step in progress at checkpoint. New empirical outputs and runner self-tests not yet verified. No duplicate run. Do not treat the synthetic result as a result for the focal species. No Part I, main, original estimator or manuscript edits.