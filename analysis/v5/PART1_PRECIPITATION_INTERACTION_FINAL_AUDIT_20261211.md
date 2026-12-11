# Completed precipitation interaction audit: disposition relative to adopted Part I (2026-12-11)

PR266 run 48699211100 job 149694225385 SUCCESS. Actual aggregate ZIP16480059395 SHA256 c5ad07c26580eafbf7cd6c1faab19d7c0ece8cd1e06b47ec87bf829ffaae91db, all three CRCs passed. Inspected all 186 coefficient rows, six omission support rows and receipt. Independently reopened PR263/264/265 archives (all hashes match prior records, CRCs pass); C0 focal coefficient/p/intervals agree with PR265 to <=7.98e-16.

## Targeted post-discovery robustness (same 242 taxa / 186436 chroma observations)
| model | mean P x within S | block-score 95% | raw P | delete-block 95% | raw P |
|---|---:|---|---:|---|---:|
| C0 | -.105048 | [-.160410,-.049687] | .000252 | [-.174757,-.035340] | .003387 |
| C1 all mean-climate moderators | -.077600 | [-.159452,.004251] | .062976 | [-.197673,.042472] | .203593 |
| C2 plus mean geography moderators | +.034406 | [-.083299,.152111] | .564433 | [-.167536,.236348] | .736864 |

C0/C1/C2 standardized fixed information condition numbers 22.145/22.635/1276.434. C2 sign changes and uncertainty grows; this is sensitivity to added predictors, not proof of geographical confounding or absence of a biological effect. No independent inference family.

All three southern sectors are empty in this cohort: their omission is exactly the full fit, NOT three validation replicates. Nonempty northern sectors (longitude -180:-60, -60:60, 60:180) remove 64889/111997/9550 records, retaining 139/179/174 taxa, respectively. Focal C2 betas -.061389, +.072776, +.020870, all intervals include zero under both methods. Corresponding condition numbers 31146.292/1154.050/2229.923. Geography-adjusted results not stable enough for a mechanism claim.

## Direct comparison to adopted V14.3 R2 (PR207, merged)
PR263 is the actual same-regional-estimator extension of the adopted R2 (same original cohort, scales, draws and weights, main effect plus interaction and squared terms). PR264-266 are distinct V18 observation-level supplementary diagnostics, NOT adding one variable to adopted R2 or independent replications.

Actual PR263 aggregate, focal seasonal chroma slopes:
| grain | M0 additive | M1 product | M3 product + squares | M3 crossed pointwise 95% |
|---|---:|---:|---:|---|
|1°|+.205943|+.188864|+.193804|[.044351,.304303]|
|5°|+.226287|+.203925|+.184574|[.017397,.343961]|

In M3, the seasonality slope is evaluated at standardized P=S=0; not a global average derivative. Both grains retain positive pointwise intervals, no new adjusted confirmation. M3 product slopes -.087855/-.040000, both crossed intervals include zero. 1°/5° M3 annual-rain angle slopes +.177788/+.169034, both crossed intervals include zero, radiation-angle -.187533/-.048012 with only 1° crossed interval excluding zero. Thus the original regional directions are retained under polynomial extension; no general precipitation interaction is established. Historical Holm30 support remains zero; do not upgrade main effects to confirmatory evidence. Original adopted coefficient table and manuscript unchanged.

## Disposition
Retain adopted V14.3 additive R1/R2 as-is. PR263 is an informative same-estimator sensitivity to nonadditivity; record PR264-266 as additional hierarchical exploratory work including the positive PR265 result and failed robustness. Do not promote PR265 to primary, do not substitute V18, do not claim dry-niche modulation, adaptation or an explanation of Part II. No further moderator search within this question. All completed results preserved, no main/manuscript edits or merge.
