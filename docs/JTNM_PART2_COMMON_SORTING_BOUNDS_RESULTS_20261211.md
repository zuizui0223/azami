# Part II: common phenotype sorting under missing climate support — results
Executed against the actual PR259 aggregate artifact 16422442150, SHA256 d0ab6fc740760cad55b0b826bd965eeb6d6b78e0fd06842572e61e6de199db2a (161089 original records). Design frozen in JTNM_PART2_COMMON_SORTING_BOUNDS_DESIGN_20261211.md.

## Results
All 960 settings (240 summaries, 480 introduced/native split matched pairs) retained. Each has 27 strictly positive observed phenotype state probabilities in both shared and excess climate components. Missing native reference mass is allowed arbitrary independent phenotype composition in each component. This is an outer relaxation of a coherent climate-bin completion, not an estimate of biological selection.

Represented support, introduced vs native:
- BIO15, BIO15_RSDS, PC3: for each species, all 24 settings per representation incompatible with an exact common phenotype multiplier under the outer model.
- PC5: 12/24 compatible in each species.
- original5: 22/24 compatible in C. arvense, 24/24 in C. vulgare. Under D1_PC3 weighting both coarse and quintile are compatible in all four settings per resolution per species. Incompatible C. arvense original5 settings occur only with coarse original5_bins weighting (2/4).
- Native observer splits also yield exact incompatibility for all BIO15, BIO15_RSDS and PC3 settings. Hence exact nonfit alone is not evidence for introduction-specific biological sorting.
- Positive-only support: all 480 settings are infeasible, including all native split settings. This floor is sensitive to treating tiny supported masses as known.

D1_PC3, BIO15_RSDS quintile, represented support (minimum further uniform dilution of the *known* transported masses necessary for compatibility; bisection tolerance 2^-18):
| Species | Introduced comparison | Native split | Introduced strictly larger |
|---|---:|---:|---:|
| C. arvense | 3.81–3.86% | 2.29–4.76% | 2/4 |
| C. vulgare | 6.87–8.46% | 3.21–5.41% | 4/4 |

For C. vulgare, the introduced comparison has greater incompatibility across 17/24 BIO15_RSDS settings at represented support; native split has greater incompatibility in the remaining seven. For C. arvense the corresponding counts are 11/24 vs 13/24. These are dependent sensitivity settings, not independent replications or p-values.

The represented-support original5 excess missing mass is 49.93–50.62% in C. vulgare for coarse D1_PC3 and 85.09–87.40% for quintile D1_PC3. The analogous C. arvense ranges are 22.76–23.71% and 79.70–81.52%. Independent filling can therefore eliminate exact incompatibility. A feasible outer solution does not demonstrate attainability by coherent per-climate-bin completion or biological history.

## Checks
100 synthetic randomized feasible partial-mass cases passed, alongside deterministic compatible, incompatible and empty-support checks. Maximum source identity error 9.855e-12, successful-LP primal residual 1.791e-15, dual gap 2.869e-15. No boundary solutions. All exact full-support incompatibilities checked against constant log-ratio contrast when defined. No raw-data reacquisition, new predictor fitting, endpoint selection, Part I edits, main-branch merge or manuscript edits.

## Scientific scope
The constrained two-axis analysis gives a larger descriptive context-dependence discrepancy in introduced C. vulgare than in its native split across all four primary weighting/background specifications. The five-axis represented-support analysis does not rule out a common multiplier. No inference of adaptive selection, heritability, genetic reorganization, or a specific invasion mechanism follows. The necessary remaining biological discrimination is source-population sorting vs environment-dependent expression; the existing aggregate data do not identify these processes. 
