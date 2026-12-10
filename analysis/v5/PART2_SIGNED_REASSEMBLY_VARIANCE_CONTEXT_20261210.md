# Companion variance/isolation checkpoint for signed reassembly (2026-12-10)
PR218 companion run 48449297978 SUCCESS. Actual downloaded aggregate 16357217794 SHA256 05d389c302824dcdbf4866fd61184f743edbce20f0b7ccbd01b3394c67d09a6d; all seven ZIP member CRCs pass. Local check of 2526 projected overlap rows, 1684 variance rows, 501 support rows, 96 local-dispersion rows. Unique keys and exact all seven support/count-field matches; overlap+TV discrepancy <=3.33e-16, total=within+between discrepancy <=1.52e-14, variance ratio identities <=6.40e-14. No raw-data refit. Atlas PR218 is a separate result from PR221 signed response transfer.
## Whole native vs whole introduced (no climate split)
Joint covariance trace ratios introduced/native:
| species | weighting | total | within-cell | between-cell |
|---|---|---:|---:|---:|
| CA | cell_observer | .838330 | .978499 | .603318 |
| CA | record | .888907 | .902517 | .576190 |
| CV | cell_observer | 1.017459 | 1.028299 | .994901 |
| CV | record | 1.014517 | 1.027623 | .774323 |
Under equal-cell/observer weights, CA absolute trace changes -0.465599 total, -0.038787 within, -0.426813 between: reduction mainly between cells. Under record weights, CA total reduction -0.333280 contains -0.280250 within, -0.053030 between; do not claim the absolute partition is weighting invariant. Both weights indicate proportionally stronger CA between-cell contraction than within-cell contraction. CV total and within-cell approximately maintained under both weights; between-cell component weight-sensitive. Not a tested species difference or true population/genetic variance. No causal founder-effect inference.
## Local isolation diagnostic (PR218 estimates)
Mean squared inter-observer differences within a one-degree cell, >=10 distinct observers. Spearman rho with distance to fifth other occupied cell within same range, source all wild observations:
CA native joint -.227680 (473 cells/16 blocks), introduced +.033311 (386/12); CV native -.076160 (377/10), introduced -.190141 (485/24). Descriptive only; no spatial model or common support contrast, photo error and coverage unresolved. No inference that isolation causes variance loss. Local dispersion is observer-level photo phenotype heterogeneity, not within-population heritability.
## Disposition
Retain companion results and weight sensitivity as context. PR221 local signed responses are a distinct estimand and remain the active task; do not substitute atlas or isolation correlations for cross-destination prediction. No new model, significance search, main or manuscript changes.
