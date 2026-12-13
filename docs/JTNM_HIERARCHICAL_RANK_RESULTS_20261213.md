# Hierarchical JTNM: geographic covariance partition and local ranks (2026-12-13)

Original S2 access remains blocked (PR301 HTTP403); no raw fit, alternate route or permission changes. Source-free simulation plus actual previously available PR277 aggregate audit. Main, Part I, R3/R4 and manuscript unchanged.

## Estimands and uncertainty
On the same global midrank-feature scale, partition the record-weighted cross-covariance exactly into the within-site covariance average and the covariance of site means. Compute weighted-rank influence derivatives for the within component from within-site centered feature products, between influence by difference. Independently replay direct between covariance; 24 weighted finite-difference checks, two site-specific monotone invariance checks, and one paired signed-score cancellation check pass. Separate local signature: equally weight site-specific midrank cross-covariances; fixed 8 observers with two records each, full depth sensitivity. Same 9 linear/81 enriched cross-block features as stage 4. Local rank mean is a finite-depth observed signature, not a latent copula, biological tolerance or a test of the distribution of local directions. Group-specific monotone transforms preserve local ranks for the same roster. Use jointly connected site-observer components across both arms and signed scores for paired covariance, versus separately corrected covariance for disjoint arms. 499 Gaussian quadratic-form draws, not exact test.

## Fixed simulation results
12 scenarios × 3 component settings (12,32,64 per arm) × 150 replicates = 5400 datasets, 54000 slots, 360 summaries. Strong illustrative alternatives; unequal-depth and ties retained. Shared observer and spatial-dependence stress. At 32 components:

| Scenario | Global enriched | Global-rank within enriched | Between enriched | Local fixed enriched | Local fixed linear |
|---|---:|---:|---:|---:|---:|
| Between only | 1 | 1 | 1 | 0 | .0467 |
| Local marginal shift only | .980 | .9867 | .9533 | .0133 | .0400 |
| Within reversal | .760 | 1 | .040 | 1 | 1 |
| Within rewiring | .1133 | 1 | .0067 | 1 | 1 |
| Within nonlinear | .0067 | .440 | 0 | 1 | .0467 |

Global and within-global signatures can truly change without a change in local rank dependence. These are different estimands, not global false positives. Six null/local-null scenarios: local fixed linear .0067–.0867 (one elevated Wilson95 lower .05135), enriched 0–.0467 (conservative). Local nonlinear enriched power .9933/1/1 at 12/32/64 for stipulated strong effect. Paired-same at 32: global linear rejection .0467 joint vs 0 ignoring cross-arm covariance, trace .115806 vs .212749; local linear .0267 vs .0067. Not universally conservative if shared-arm covariance differs in sign. Unequal-depth fixed vs full no demonstrated calibration advantage. Residual spatial AR1 rho=.85 across geographical components and site/observer/record fields: local linear rejection .9333/.9533/.9467, enriched 1/1/1. Graph independence is insufficient; no empirical adoption pending residual spatial dependence audit. Observer structure stress showed no conspicuous inflation under this particular scenario only.

## Actual prior aggregate
Artifact16599944000, SHA256 cfbf51f619d6ed1c0ae36764a01cca6b74b7885e8758046f37297446405d0570, nine CRCs pass. Joined all6840 PR277 slope/decomposition rows, maximum identity error9.20e-15. All480 fixed 500km/full comparisons retained; for120 mean endpoints pooled/within signs differ CA native0/30 introduced1/30; CV native0/30 introduced3/30. Small slopes included, no significance or independent replication. CV BIO4-chroma record pooled+.079476, within+.044079, equal-component-.01057, NA omitted-.05287. This is arithmetic on prior regression estimates, NOT new empirical local rank fit.

## Reproducibility and boundary
54000 rows/360 summary cells independently regrouped, rejection counts and rates exact; full simulation replay not claimed. Source SHA256 b36037240a33332313027fb5a4894789253e07f04403fbbabcce437c7b349d8c; summary 12cdea2cff0b108f6add752a40937e35a7450dae09c4cf3c67f0ae5f039d0eec; draws 70bc665840abc2b0aa64a0d2bb0b9a4b633e322317563f992a0b3ea71c59dbdb. Empirical audit script 573c901d418147083474148fda2df1d455537935f8c9859fead9280a58d73d6f. Local source/results bundle SHA256 550df8ffd1e19b9168b8782a3d51d5cf6eee9e7b830fe65aefe01576c956309b, 11 CRC-verified members, includes prior dependency and actual aggregate. Run OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python jtnm_hierarchical_calibration_20261213.py OUTPUT_DIR all. No new workflow launched. Next distinct questions: local direction-spectrum heterogeneity at fixed mean and cross-component spatial covariance calibration; actual S2 authorization remains required.