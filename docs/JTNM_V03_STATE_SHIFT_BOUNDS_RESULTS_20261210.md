# JTNM Part II: phenotype-specific climatic displacement lower bounds and v0.3 checkpoint
2026-12-10 JST. Author explicitly requests Part II only. No S1 work, prediction optimization, new climate model or main/manuscript edits.

## New completed deterministic analysis
Original PR241 aggregate ZIP 16381680855 SHA256 1781289d828125eaccadc39f1478e2d4ba94c74d3e07e659eb34f855fe3a0681 and all 8 CRCs verified in current local container. Exact executed script (minor comment clarification only) Git blob acabe22c096f286d59f32071db034ad92b246bc9 matches commit 4980e5a9. All 33540 effect draws, 2580 geometry draws, 215 comparison groups, 23220 conditional-state draws, 11610 consolidated state rows and 1290 group rows retained. 500 source-free finite-probability bound tests passed. Original 161089 observations represented, no new raw fit. All weights and both existing domains retained; annual PC3/full-record primary.
Let p_N,p_I be the original marginal climate densities; g_N=(p_N-p_I)_+/p_N, g_I=(p_I-p_N)_+/p_I (zero at absent denominator). For a fixed native-q20/q80 phenotype state t, K_r is its conditional climate density and x_r=E_{K_r}g_r=P_r(excess climate component|t). Since 0<=g_N,g_I<=1 and g_N+g_I<=1, TV(K_N,K_I)>=E_{K_N}g_N-E_{K_I}g_N>=x_N+x_I-1. Thus L=max(0,x_N+x_I-1) is a rigorous lower bound on the estimated conditional-distribution TV. Zero state mass remains undefined. For numerical excess mass <=1e-12, use conservative zero participation; small numerical probability clipping only. Depth estimates average valid draw-level bounds, not bound derived from averaged ratios. No upper bound or equality across state-specific true TVs follows.
Whole-range annual3 ranges across all nine single-trait low/middle/high states:
|Species|record min/max|observer min/max|
|---|---:|---:|
|CA|.497968/.520151|.498421/.520080|
|CV|.214994/.262106|.215803/.267062|
All 18 species-by-state primary lower bounds are positive, also under observer weighting. These are raw occupancy, not common-availability adjusted conditional estimates.
|Comparison|Regions|all 9 bounds >.25 under both full weights|all 9 >.50 under both|
|---|---:|---:|---:|
|CA introduced|50|50|48|
|CV introduced|74|73|61|
|CA native leave-out|40|27|17|
|CV native leave-out|37|23|11|
Thresholds .25/.50 are previously used descriptive reporting points, not significance or ecological equivalence. Both full weights reuse observations; 124 recipient regions share native reference distributions; region groups are not independent invasions. Regional excess mass can be high when comparing a restricted region to the whole native range. Native comparisons differ in support/geography. This result establishes that conditional climate displacement is not confined to one measured single-trait category in the estimated distributions, not identical state shifts, increased niche breadth, adaptive expansion, or selection. Joint phenotype states have not been tested by this bound. Prior v0.2 availability correction is distinct.
Local aggregate ZIP jtnm-part2-state-shift-bounds.zip SHA256 24b2aed29966acbb28c9a22da1fe4f100e107291e168b578e258044d056b603d, all 5 CRCs verified.

## v0.3 direct state niche implementation
Frozen design a413061b, implementation 52c65796, workflow 3e4cb21b. Compare native q20/q80 hard single-trait states and full 27 joint combinations, same 16 original D1 whole-range comparisons. Direct conditional climate breadth, TV, HDR outside mass and exact common-state composition decomposition B_I-B_N = (W_Im-W_Nm)+(A_Im-A_Nm)+[(B_I-B_Im)-(B_N-B_Nm)]. All states used in partition sums; small states not exported as supported estimates. No new thresholds fitted.
[Run 48544243234](https://github.com/zuizui0223/azami/actions/runs/48544243234), job 149144023361: Python lint and source-free tests passed, including parallel expansion, pure frequency change, zero state, opposing shifts and actual small D1 lattice. Source restoration failed before empirical processing: gh Resource not accessible by integration HTTP 403. New workflow was created with read-only contents permissions; exact failing resource permission not independently identified. No permissions escalation, alternate access route or retry. No empirical v0.3 output exists. The remaining step requires a properly authorized original S2 environment; run the module after the existing authenticated preparation and original D1 archive checks. No claim that the conditional-width decomposition has been empirically verified.

