# JTNM: finite-depth and marginal-imbalance negative controls (2026-12-13)

## Execution boundary
Run 49045950783: both species passed dependency installation, lint and the corrected source-free numerical contracts, then both failed during original confidential source restoration (HTTP 403, Resource not accessible by integration). No regional empirical computation or artifact; private cleanup succeeded. Stop unchanged retries and do not switch credentials or data routes. Source owner/administrator authorization is required to resume the fixed empirical design. This checkpoint uses only the already authorized, previously downloaded aggregate PR218 A artifact and synthetic data. Part I, main, manuscript and previous fixed numerical definitions unchanged.

## Empirical marginal-only audit
Actual artifact 16363638749, SHA256 ccac0c789d45929a450bc61c9acae19c936fd1442e47b3db16981947a3472e0f, all seven CRCs pass, source161089. Exact 201 TDWG3 depth16-eligible comparisons; 1206 observer/record/depth16 annual3 and trait3 rows. Original four draws, no new draw. For each region D_E-D_T is the annual3 minus trait3 marginal TV. Conservative four-draw minimum gap is min(annual TV)-max(trait TV); these extrema are not confidence intervals or necessarily paired draws.

|Species|Comparison|n|Observer gap mean|Depth16 gap mean|Annual TV depth-minus-observer mean|Trait TV depth-minus-observer mean|Depth16 positive gap|Positive conservative minimum|
|---|---|---:|---:|---:|---:|---:|---:|---:|
|CA|introduced|50|.755005|.481454|.020521|.294072|50|50|
|CA|native LOO|40|.610221|.337006|.029824|.303039|38|35|
|CV|introduced|74|.707441|.414233|.020159|.313367|74|72|
|CV|native LOO|37|.565202|.278820|.031123|.317504|36|31|

Gap shrinks in 201/201; positive mean depth16 gap 198/201, conservative positive minimum188/201. This supports descriptive relative repertoire sharing, not proof of equivalent local biological trait distributions. Depth16 changes sampling measure from all-observer KDE to four finite draws, not a new causal effect or independent regional replicates. No joint regional estimates inferred.

## Source-free exact finite-lattice diagnostic
One scalar E and one scalar T, original h=.5, step=.25, linear deposition, finite Gaussian truncation4. Independent Gaussian samples in both ranges. Native means0, SD1; introduced means (E,T)=(0,0),(2,.15),(.15,2), SD1. Fixed seed20261213. 1000 repetitions per scenario at n=16,64,256,1024 per arm; 12000 exact estimates. Same-arm marginals are explicitly held fixed when forming their independent-product joint densities, which return both excesses and cancellation zero in all12000 checks. Define F,R and eF=F-D_T, eR=R-D_E as PR298, gap=eF-eR. Exact finite-product grids, no numerical MC for TV.

|Scenario|n|Mean eF|Mean eR|Mean gap|Positive gap fraction|
|---|---:|---:|---:|---:|---:|
|Climate shift|16|.126048|.022147|.103900|.944|
|Climate shift|64|.069980|.006441|.063539|.973|
|Climate shift|256|.032811|.001930|.030881|.929|
|Climate shift|1024|.011464|.000959|.010505|.808|
|Trait shift|16|.022635|.126223|-.103588|.055|
|Identical|16|.088602|.091844|-.003242|.489|

A positive gap can occur with no true E-T association, and reverses under swapped marginal displacement. The finite sample kernel mixture is not the product of the empirical marginals, even if observations were sampled independently. This is a counterexample, not an empirical null distribution or numerical correction for S2, nor proof that PR298's whole-range difference is wholly sampling artefact. High-dimensional effective conditional support differs.

## Fixed marginal pairing-reference pilot
150 datasets per scenario and depth n=16/64 (900 total). Same mean displacement (2,.15) and SD1; scalar Gaussian correlations native/introduced (0,0),(.6,.6),(.6,-.6). Independent within-arm random permutations of complete trait values (99 per dataset), leave all empirical E/T marginal densities exactly fixed, compare observed gap to mean shuffled gap. Exact finite KDE. The two-sided Monte Carlo rank P uses 1+ count divided by100; these are simulation rejection frequencies only. Exchangeability is conditional on the simulated iid independence; real clustered observations require an explicitly justified blocked null.

|Scenario|n|Observed gap mean|Permutation mean|Centered gap mean|P<=.05 fraction|
|---|---:|---:|---:|---:|---:|
|Independent|16|.101536|.100438|.001097|.026667|
|Independent|64|.066563|.068764|-.002200|.060000|
|Same positive correlation|16|.134744|.099835|.034909|.266667|
|Same positive correlation|64|.185587|.066136|.119451|.786667|
|Reversed correlation|16|.134987|.104854|.030132|.086667|
|Reversed correlation|64|.141502|.064426|.077076|.540000|

Independent pairing reference controls finite-depth imbalance in this toy null; same-correlation results show it is NOT a test of change in dependence between ranges. Neither centered gap nor P is a pure copula difference or a causal effect. Do not promote this synthetic pilot to an S2 result. Next substantive comparison after authorized data access: preserve fixed PR301 draws and explicit support; (1) reproduce both directional TV and their marginal baselines, (2) within-arm marginal-preserving pairing reference with geography/observer constraints and support failures, (3) common-dependence reference in pre-smoothing rank space, independently validate calibration under invariant association and unequal marginals before use. Native-region controls and biological measurement limits remain separate. No threshold search.

## Reproducibility
Two complete local executions, all seven output files (six CSVs and receipt) byte-identical. Scripts and actual original aggregate provided in local companion ZIP; no raw S2 or private credentials. Local script SHA256:
- jtnm_depth_reference_20261213.py: 1beff89e443bf94ec9c2e44facae8c5e62219b98ea6b0ff220950a0fef8bb6bf
- jtnm_permutation_reference_20261213.py: 0eb9b0f34c54cfe9404121dfdeb553b12d4a712de138aca1f1158d241cfeb7a3
No new empirical fit, no causal/fitness/physiological/genetic claim, no main merge.
