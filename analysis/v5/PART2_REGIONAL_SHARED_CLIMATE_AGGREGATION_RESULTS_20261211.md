# Aggregation scale of shared occupied climate and continuous trait redistribution (2026-12-11 JST)

Post-hoc aggregate-only continuation after PR255 regional common-climate and whole-range continuous multivariate transport. Actual regional ZIP16462600935 SHA256 cf661efe7f0c92e48e8c90a2e6a3bb2faea70496afbfba5edf8953f0b71bc4b1 and multivariate ZIP16424801365 SHA256 ec5ff74b2b505a79d1a740aac68723d9fe9782d7278b1d5ad2e5128158eaf488 independently reopened; six CRCs pass. 1809 complete regional rows and198 summary rows. All regional signed mean and mass identities and six original annual_PC3 pooled mean identities checked; max error4.4408920985e-16. New local executable regional_shared_mass_audit.py produced150 summary rows and6 overlap bound rows (three repeated trait labels per species; overlap is independent of trait). Same161089 observations, no new fitting, private source access, threshold tuning, or statistical inference. Primary raw record-weight annual PC1–3, no common-availability weighting, no observer/month balancing.

## Shared mass depends on the aggregation order

Fix the same contemporary full-native climate density p and regional introduced densities q_j, with eligible regional record-count weights w_j. For alpha(q)=sum min(p,q), concavity gives alpha(sum_j w_j q_j) >= sum_j w_j alpha(q_j). This is an overlap inequality, not a biological mechanism. Whole-range raw pooled target includes 106 CA /178 CV records outside the eligible regional roster. If epsilon is their probability mass, the whole-range target differs in TV from the eligible pooled target by at most epsilon, so |alpha(full target)-alpha(eligible pooled)|<=epsilon. The identical original annual PC scaling and linear deposited/smoothed densities permit this comparison. The 201 original region roster is unchanged.

|Species|Full pooled overlap|Record-weighted local overlap|Excluded target mass|Eligible pooled overlap bound|Aggregation gap bound|
|---|---:|---:|---:|---:|---:|
|CA|.248017|.131271|.002612|.245405–.250629|.114133–.119358|
|CV|.380468|.169962|.004038|.376429–.384506|.206467–.214544|

Thus the aggregation effect persists even under a worst-case bound on excluded record mass. Bounds are deterministic, not confidence intervals. Climate overlap is a property of the KDE probability distributions, not percentage of actual records matched one-to-one or actual environmental similarity.

## Weight the shared mean difference by its probability mass before integrating

For each comparison j, let d_j be the raw signed trait mean difference; c_j the normalized common-climate mean difference; alpha_j the retained common climate mass. Exactly d_j = alpha_j c_j + r_j, where r_j is the difference of the two own-remaining components. For group weights w, the shared contribution is sum w_j alpha_j c_j, NOT (sum w_j alpha_j)(sum w_j c_j). In particular, positive average c_j need not imply positive aggregate shared contribution if alpha and c covary. Full pooled and region-first decompositions are different estimands.

CV chroma (native trait SD units, all_common):
|Scope/weight|Raw mean difference|Mean overlap|Mean common-climate difference|Shared contribution|Remaining contribution|
|---|---:|---:|---:|---:|---:|
|Whole pooled record|.164141|.380468|.200324|.076217|.087925|
|Eligible regions count-weighted|.164611|.169962|.196329|.039795|.124816|
|Eligible regions equal|.148718|.126930|.169274|.025022|.123696|
|North America equal|.189980|.150145|.207717|.033461|.156519|
|North America count-weighted|.196065|.192634|.223531|.048654|.147411|
|Other introduced equal|.010368|.049090|.040377|-.003273|.013641|
|Other introduced count-weighted|.022358|.067426|.073304|-.000271|.022630|
|Native LOO equal|-.007392|.285551|.031314|.011170|-.018562|

Shared signed fractions .464336 pooled, .241753 region count-weighted, .168250 region equal, .176127 NA equal. These fractions describe mathematical contributions to observed differences, not causal explained fractions. Ratios unstable when full mean near zero; all signed components retained, not interpreting such ratios as effects. Outside North America the positive normalized mean common-climate contrast coexists with a small negative weighted shared contribution. Other-region support remains weak; no evidence that high chroma is universal or that climate causes the remaining contribution. Own-remaining climate distributions differ between ranges and do not isolate climate composition from conditional trait change.

The earlier adjusted D1 PC3 background-weighted pooled CV shared contribution (~67.6%) is a different probability measure; do not compare as if it were this unadjusted region-first decomposition. The strong regional common-climate conditional difference is valid on its restricted support, not a demonstration that most of the entire observed shift occurs in locally shared climate. This audit sharpens the support/scale interpretation rather than retracting the positive conditional comparisons. All three scalar traits, three fixed support specifications, both species and two regional weighting summaries retained. No main, Part I or manuscript changes.

Local outputs: regional_shared_mass_decomposition.csv, aggregation_overlap_bounds.csv, regional_shared_mass_receipt.json and regional_shared_mass_audit.py. The concurrent PR257 joint climate x measurement-count run48694561267 is distinct and not used here; at checkpoint source restoration, benchmark retrieval and synthetic tests passed, empirical calculation in progress. No claim of its result until verified.
