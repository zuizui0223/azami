# PR226 — verified empirical marked-SDM sensitivity and method decision (2026-12-10 JST)

Fixed design dea243ae; execution 43a4f7e89a6b22fe2bcf48229127ef53ae63fd51. Run 48461893349 both jobs SUCCESS. Actual locally mounted aggregate ZIPs independently verified SHA256 and CRC:
- CA 16362680428: 32fcaa887e2863d8af9b6f1cf2b1fc266f50e5277e54d546758ac29c148c4bdb
- CV 16362815589: 3401e41c0497fdfd7e15fecebc7d9c2aff9414b16380dde8d7c3fcd1a20e22cd
36 score, 192 HDR, 96 paired geometry, 24 support, 12 fit diagnostic rows; verified unique keys, cohort counts, support nesting, exact aggregate log-score and MSE gain identities, volume/Jaccard identities, probability bounds and paired geometry differences. Aggregate verification is not an independent refit.

## Primary predictive scores
Native-only training, held-out spatial folds AND global observer halves. Exact all-record KDE h=.5; conditional mixture uses same marks restricted to fixed historical climate calipers and weighted donor ESS>=10. Identical eligible targets for both models; no outcome selection. Equal block/observer weights; 399 conditional block bootstrap (fixed training fits).
| Species/domain | Conditional minus constant log score [95% interval] | Constant minus conditional MSE [95% interval] | Distinct supported blocks |
|---|---|---|---|
| CA native | -.308059 [-.521528,-.137563] | -.015867 [-.030912,-.004034] | 11 |
| CA introduced | -.547648 [-1.129991,-.197127] | -.042392 [-.064171,-.018489] | 9 |
| CV native | -.285710 [-.357768,-.217749] | -.021834 [-.030529,-.012856] | 10 |
| CV introduced | -.472727 [-.655125,-.291094] | -.075113 [-.116231,-.038707] | 11 |

All four log-score and MSE intervals negative. Not just a Gaussian-model failure, but not a proof of no ecological climate effect: local conditional KDE has smaller effective donor samples than pooled KDE, different smoothing bias/variance, and poor environmental coverage. Heldout native forecasts also fail; no evidence of an *invasion-induced* loss of climate–trait coupling. Do not compare magnitude of gains across Gaussian and KDE (different supports and scaling). PR225 SDM scores concern a different estimand (within-block relative record intensity, not absolute distribution or establishment probability).

## Environmental support
| Species/domain | All marked | Eligible before matching | Supported after target gate | Pre-gate mean support mass (equal block) | Mean donor ESS on supported targets |
|---|---:|---:|---:|---:|---:|
| CA native | 45875 | 45806 | 39186 | .425182 | 200.58 |
| CA introduced | 40577 | 40520 | 8827 | .415179 | 54.61 |
| CV native | 30560 | 30548 | 24406 | .645182 | 109.09 |
| CV introduced | 44077 | 43822 | 7866 | .156052 | 34.58 |

Block-weighted support mass differs from raw record proportions; pre-gate support mass is not final analysis mass. Only 21.75% CA and 17.85% CV of all introduced marked records retained after support gate. No prediction beyond support.

## Continuous geometry
Equal descriptive means over 6 split-halves x 2 MC replicates, not independent replication or CIs. Target climates identical by construction in both forecasts.
| Species/domain | 3D trait density overlap constant/conditional | 8D joint density overlap constant/conditional | 8D joint Jaccard constant/conditional |
|---|---|---|---|
| CA native | .883200/.854810 | .767133/.742856 | .575836/.556987 |
| CA introduced | .812268/.776440 | .674556/.626580 | .489305/.504219 |
| CV native | .863627/.841428 | .679991/.647417 | .525331/.503934 |
| CV introduced | .830165/.776753 | .621800/.566122 | .478012/.462219 |

Every one of 12 introduced split-half x MC replicates for each species had negative joint density-overlap gain (CA range -.093218 to -.017248; CV -.145436 to -.015432). Jaccard mixed, especially CA introduced; do not equate increased HDR set overlap with improved probability predictions. 190/192 HDR rows pass fixed MC stability gates (2 CA native joint rows fail); all introduced rows stable. MC repeatability is not ecological uncertainty. No inference from lower 8D than marginal overlap.

## Disposition
Stop native annual-climate-only mark model search as stipulated. Retain PR225 relative record intensity and empirical native vs introduced geometry, PR226 adverse predictive result as supplementary/secondary diagnostics, not replace fixed R3/R4. No claim that traits improve species SDM (factorization leaves marginal unchanged), no general decoupling mechanism, no directional adaptation, no true occupancy, no ancestry, and no invasion-induced rewiring inferred. The supported restricted result: transferable annual-climate relative record-intensity model, but no added out-of-spatial/observer-block continuous mark forecast skill over native unconditional distributions under either tested specification. Regional and support differences are substantial. A new distinct question (if justified by prior audits) is descriptive conditional phenotype differentiation after standardizing shared environmental availability rather than another native prediction model. Main/manuscript unchanged.
