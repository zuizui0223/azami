# R4 measurement eligibility audit — verified 2026-12-09
Run [48310471881](https://github.com/zuizui0223/azami/actions/runs/48310471881), job 148325962262, head f82abd579189a35804fe39862e86d4669deca4a0: SUCCESS, all steps. Downloaded aggregate 16289205810 (4778 bytes), SHA256 cd6a6df760586468b91a636ef1535a8ebf15dcffdc52fa17b666bed6e724f695 matches API and ZIP CRC passes. Receipt COMPLETE. Independently inspected 40 eligibility, 8 bounds, 4 contrast, 104 calendar rows; unique keys, bounds arithmetic, month mass sums verified. Four historical equal-group low-chroma contrasts replayed by execution. No independent raw refit.

## CV measurement availability
Equal geographic group weights, analogous -> annual-core exterior, same selected cell groups / local support. Denominators contain pre-measurement wild photo observations, not independently confirmed flowering heads.
| Stage | 31 paired cells (18506 source observations) | 21 local strata (31810 source observations) |
|---|---|---|
| archived measurement row | .774326 -> .788703 | .769693 -> .819491 |
| chroma available | .690773 -> .705499 | .658628 -> .711713 |
| angle available | .635305 -> .649215 | .606106 -> .659313 |
| outline available | .663430 -> .673773 | .634075 -> .682928 |
| joint eligible | .598843 -> .618403 | .563957 -> .622512 |
All five marginal availability estimates increase in CV exterior climate. CA paired joint .687956 -> .637876, local .609994 -> .683735. Direction varies by scope. No new significance tests. This does not identify detection or misclassification error, or conditional availability given true trait value.

## Missingness limits
Sharp arithmetic bounds conditional on group weights if a hypothetical low-chroma indicator is defined for every observation and observed indicators are correct, with arbitrary missing outcomes. Some source observations may lack flowers, so this hypothetical estimand need not correspond to a meaningful biological population. Bounds are NOT confidence intervals.
| Species/scope | Observed difference | Hypothetical full-source difference bounds |
|---|---:|---|
| CA pairs | +.034580 | [-.301245,.372923] |
| CA local | -.005762 | [-.388632,.317639] |
| CV pairs | -.086286 | [-.464065,.318690] |
| CV local | -.051847 | [-.459814,.353718] |
All bounds contain zero; no nonparametric sign identification for arbitrary missingness. CV calendar-month distribution TV (analogous vs exterior) pairs .075853 all source / .086895 joint, local .110154 / .114377. Source-vs-joint within class TV pairs .108260/.090094, local .129877/.084025. These are calendar proxies, not matched phenophases; composition differences cannot by themselves explain or exclude trait bias.

## Decision
The simple hypothesis of lower *overall* measurement availability in CV exterior climate is not consistent with these descriptive rates. Trait-dependent selection and color error remain unresolved. Next narrow diagnostic: fixed already-measurable chroma observations excluded by additional angle/outline gates, retain native scale/quantile and geographic group support, no phenotype imputation or threshold/model search. No biological selection/fitness or causal climate inference. Main/manuscript unchanged.