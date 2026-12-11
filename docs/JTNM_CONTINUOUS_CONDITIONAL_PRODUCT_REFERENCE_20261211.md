# JTNM — conditional independent-product reference and certification bounds (2026-12-11 JST)

Continuation of the fixed continuous joint phenotype x climate analysis, S2 only. No new model fitting, external taxa, hard phenotype categories, source restoration, or duplicate workflow. Run48701603034 remains in its empirical calculation step at the latest check; no output artifact exists yet. This audit does not claim the new 4D/6D empirical result.

## Verified inputs and execution
Actual original single-axis ZIP16422465791 SHA256 f047a23c01fee12c1e91465c95aa367098195091ff867b21d6874405dfd15910 and multivariate ZIP16424801365 SHA256 ec5ff74b2b505a79d1a740aac68723d9fe9782d7278b1d5ad2e5128158eaf488 reopened; all eight member CRCs pass. COMPLETE receipts,161089 observations each,90+198 unique summary rows. All96 common-climate scalar conditional TV triplets retained (two species, three original record measures, sixteen original climate representations); exact common mass agreement and scalar conditional >= pooled inequalities checked. Twelve BIO15/PC3 comparisons correspond to the pending full joint run. Local source-independent Python module conditional_product_reference.py SHA256 c36df31c4da7c44e45fd7bd3eea9fd07a2f44ee63aace1f43392ff3a09d83101. Four explicit synthetic cases plus1000 seeded random pairs, all interval/triangle/marginal/swap identities pass, maximum tested swap discrepancy0. Second execution all three aggregate output files byte-identical. Output conditional_product_bounds.csv SHA256 0a19f2c68f9bfeb7af9be1b5add84646933ca59b5e86f218a56b350632f5c650 (96 rows); pending_joint_thresholds.csv SHA256 609ee92977d90b674f5dc253a6de1929886282af403dcdfcd87a75a9fdd3cc24 (12 rows); receipt.json SHA256 0411bd458afbc16b697cbda8baf2e8f27e3c10abeef51c3dcd15ddb30221fa54. Executable supplied locally, not claimed committed as code in this note.

## Method
On common climate measure m(E)/alpha, let h_r(T|E) be the joint three-trait conditional distribution and U_r(T|E)=product_j h_r(T_j|E) its conditional independent-product reference. Distinguish actual integrated conditional TV C, product-reference integrated conditional TV P, and integrated half-L1 change R of signed fields h_r-U_r, all normalized by alpha. If c_j is the archived mean scalar conditional TV, the product inequality gives max_j c_j <= P <= min(1,sum_j c_j). The actual joint conditional TV is also at least max_j c_j. The bounds for P follow by marginal projection and the pointwise product coupling inequality; no assumption that scalar shifts are independent across climates. They are conservative, not necessarily sharp given all available information. Reverse triangle yields R >= |C-P| >= max(0,C-min(1,sum_j c_j)). For the pending 6D MC result use the lower numerical interval endpoint of C, not its point estimate, for certification. If the interval does not certify a positive lower bound, the existence or absence of a dependence-field change is unresolved. R is NOT a pure copula, causal interaction, or evolutionary parameter; changed marginals under unchanged association structure can change these signed fields.

The source-independent exact_reference function evaluates C,P,R, actual and product pooled TVs, and cancellation on supplied E x T1 x T2 x T3 probability arrays (numerical continuous quadrature), with zero common support explicitly unresolved. It has been tested on synthetic arrays, not fit to empirical 4D or 6D arrays. The archive mode only identifies the bounds above, and a future --joint CSV argument audits actual joint numerical intervals/status against the fixed threshold table. Does not require or publish private joint grids.

## Empirical conditional product reference bounds
All values conditional on the same common-climate normalized measure; not unconditioned product-marginal TVs of the previous audit.

|Species|Background|Climate|Lower|Upper|
|---|---|---|---:|---:|
|CA|raw|PC3|.049724|.131832|
|CA|200km|PC3|.050079|.133453|
|CA|full|PC3|.048787|.130536|
|CV|raw|PC3|.094309|.145871|
|CV|200km|PC3|.095282|.151823|
|CV|full|PC3|.095334|.150951|
|CA|raw|BIO15|.030378|.078307|
|CA|200km|BIO15|.037998|.091896|
|CA|full|BIO15|.038196|.091048|
|CV|raw|BIO15|.074040|.101585|
|CV|200km|BIO15|.068591|.099495|
|CV|full|BIO15|.068356|.098906|

Example CV200km annual PC3: observed full joint conditional TV greater than .151823 would certify that the signed conditional independent-reference departure fields change, but the lower numerical error endpoint must exceed .151823 in the MC case. Exceeding just the largest scalar .095282 is insufficient. The exact conditional product TV, actual joint TV and R are not determined by these scalar inputs. This is a diagnostic before interpreting the pending joint results, not a new positive empirical finding of trait interaction. Existing source-history, stage, illumination, background/overlap and five-variable support limitations preserved. No main, Part I or manuscript changes.
