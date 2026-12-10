# Contemporary European source-mixture envelope — CA North America
Executed locally on actual PR234 aggregate ZIP16377071557, SHA256 02615e39ee78e2e775d924c4cf0e9a2370cae81139a21614944c73bd2bb866a2, all members CRC valid. Design d61b3c12 before joint result computation, code f7da2606; committed blob cf2eccca76c5ed536ca96609cfa5cd98f40f3204 matches executed local file (SHA256 42b8b09756b634563aa728be7b2dbb595ba62636a4c6afda571709903a3e719c). Original 7839 regional/10452 draw rows and target/reference/trace/depth-average identities checked. 1467 LP cases,10758 coordinate residuals,54 summaries; all numerical certificates pass, max primal/dual error 1.09e-12. No new raw-data model. Source pool is contemporary observed European TDWG1=1 29 regions versus all-native 40; target North America TDWG1=7 46 regions, original supported PR234 roster. Guggisberg et al. 2012 (doi:10.1111/j.1365-2699.2012.02746.x) independently motivated Europe as candidate-source geography, not a quantitative ancestry assignment.

## Low chroma alone
Equal-region means, percentages:
| Weight | Europe mean | Europe min–max | North America mean | NA regions in Europe interval |
|---|---:|---:|---:|---:|
| observer | 19.3079 | 11.8723–33.1617 | 17.1694 | 40/46 |
| record | 19.5386 | 11.8590–26.7241 | 17.5435 | 40/46 |
| depth16 | 20.7974 | 10.9375–31.2500 | 16.7459 | 38/46 |
Pooled NA low-chroma proportion exactly compatible with arbitrary Europe mixture for every weight. These are empirical source coordinate intervals, not confidence intervals, inferred mixture weights or historical frequencies. No inference of absence of selection.

## Joint feasibility of 9 linear and 12 raw-moment/frequency coordinates
Distance = minimum, over nonnegative source weights summing to one, of maximum absolute coordinate discrepancy divided by that coordinate's observed full-source range width. Zero (<=1e-8) is exact compatibility of the measured summaries; positive is not a statistical rejection. Nine linear coordinates are 3 means and 6 tail frequencies; twelve additionally include 3 second moments. For depth16, compute E[Y²]=Var+mean² for each original draw first, then average. No cross-trait covariance or full density equality inferred.

| Weight | Europe pooled 9 | Europe pooled 12 | All-native pooled 9 | All-native pooled 12 |
|---|---:|---:|---:|---:|
| observer | .031543 | .066482 | 0 | .015735 |
| record | .027418 | .034784 | .000677 | .013743 |
| depth16 | .005881 | .026057 | 0 | .004219 |

Every pooled target coordinate lies within individual source min–max for all panels and weights. Joint incompatibility occurs because one common set of weights must match all summaries. A closest Europe observer mixture has low-chroma 18.5848% vs observed 17.1694%, but this residual belongs to one minimax optimum, not a unique decomposition or attributable residual. Do not infer genetic selection from the distance.

## Ordinary finite-source mismatch
All12 exact regional feasibility: 0/46 recipient regions and 0/29 (Europe) or 0/40 (all native) source leave-one-out regions, every weight. Median distances:
| Weight | Europe recipient | Europe native LOO | All-native recipient | All-native native LOO |
|---|---:|---:|---:|---:|
| observer | .147721 | .145419 | .077596 | .085225 |
| record | .171712 | .118730 | .089036 | .067302 |
| depth16 | .226872 | .188481 | .165323 | .141626 |
Different number of sources/target support and no sampling uncertainty model; native LOO is a descriptive finite-source benchmark, not an independent null or formal significance test. Pooled target is an average of 46 regions, not comparable to a single-region LOO as a test. Do not treat the 0 exact fits as biological evidence; even contemporary native regional moments lie outside the remaining native hull.

## Disposition
CA North American low-chroma frequency is compatible with geographic source composition without invoking post-introduction selection. The exact multi-endpoint envelope is more restrictive, but finite-source mismatch in native regions prevents strong biological rejection. Contemporary photographs, coarse TDWG regions, unknown ancestral phenotypes/genotype assignments, finite founder sampling and environment-dependent expression remain limitations. This is an appendix-scale independent-source motivated audit, not proof of invasion history or a replacement for global R3/R4. CV lacks equivalent source data and is not extrapolated. No main, manuscript, original estimator or Part I change. Run with python analysis/v5/part2_europe_source_envelope.py <PR234 aggregate ZIP> --out <output directory>. All cases/coordinates/summary exported locally.