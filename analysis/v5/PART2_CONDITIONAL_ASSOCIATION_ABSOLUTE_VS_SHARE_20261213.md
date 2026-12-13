# Absolute versus fractional conditional association mismatch — matched audit (2026-12-13 JST)

## Provenance
No new raw fit. Reopened the actual all_cases.csv from the verified conditional-shape audit in a8ceb0c4, SHA256 bd9f131c811ad5892df467070447b1ab8e182cc7856489653fdbb0e068147bc4, 3104 original rows. Restrict to the 832 rows from original PR289 aggregate16610795164. Match raw and local-context rows by species, comparison, distance, component, weight, HDR, climate assignment and contrast. All 624 possible local-vs-raw pairs retained in support table, 228 jointly descriptive pairs. Verify nonnegative four-component KL decomposition, exact paired difference partition, and all228 log-share identities (maximum absolute error4.441e-16). Independent rerun produced byte-identical four output files. No threshold rescue or source imputation.

Let A be residual conditional angle×outline KL after supplying both target shape marginals within each color, and K be total joint KL. Relative association contribution is A/K. For strictly positive A and K, log[(A_local/K_local)/(A_raw/K_raw)] = log(A_local/A_raw) - log(K_local/K_raw). Distinguish the absolute mismatch from denominator reduction, not causal interaction strength. All target marginals supplied; not prediction.

## CV North America, exterior versus core, paired specifications
| Context | Paired supported | Fractional association share increases | Absolute association KL increases | Absolute association KL ratio, local/raw |
|---|---:|---:|---:|---:|
| 5-degree common geography |21|21|18|0.772533–3.551375|
| 1-degree common geography |12|12|6|0.498435–1.385796|

At 5-degree resolution hard-grid absolute increases9/9, soft9/12; total joint KL increases5/21. At 1-degree all12 soft assignments, total KL falls to10.214–39.483% of raw and color KL to1.068–8.718% of raw. Association share rises3.380–7.653 fold, but absolute association only0.498–1.386 fold. All six HDR95 cases have absolute declines, all six HDR99 cases have increases. Three connected-component thresholds and two weights share observations; not independent replications. Thus relative increases can arise because color and total differences shrink faster. Do not claim stronger interactions at finer scales. Matched specification does not mean identical observation weights/support before and after geographic standardization.

All recipients and all unsupported cases retained. Need actual out-of-period PR313 pair-term prediction improvement to establish transferable statistical dependence shifts. Run49070852352 passed synthetic and public soil/LC100 preparation at this check; authorized original source restoration in progress, no new empirical transfer output. Part I/main/manuscript unchanged.

Reproduction: azami_assoc_absolute_audit.py SHA256 8ca7dc18b93736cace34fd1ae51e2deb264abf05bf10e790aee6ed0edc2d9d49; paired_absolute.csv 9680e786a86437b18497a3bb54451e824fd037623ec1aa07920c41181e3b296b; summary.csv 56f44b86abb70761da57bd3f6be708af77804aea045eae1c3a53bce8dff5f53a; support.csv acd473260ee346f50aff0af489e07b7f394b73fa2d780bb0709a186535d9c0a1; receipt d4de0c29b0e0b335a62cfcb255f812e0b791d1ecbdc8431476e4f72351e7fabb. Source CSV and executed code supplied in chat.