# R1 — authentic nuclear distribution audit: verified result and evidence adoption (2026-12-09 JST)

## Execution and independent aggregate audit
Run [48251225703](https://github.com/zuizui0223/azami/actions/runs/48251225703), job 148122686353, source c7ef53a05eadc3a0754407dbf0f8abfea6c2339a, all steps successful. Artifact 16259480296, 2138 bytes, downloaded SHA256 3fcc02a570e524e10008571970070d13e04b1cdcde5ae5ed969eb8caaddb78b0 matches API, ZIP CRC valid; four files, all 12 unique panel/metric/model rows, both coverage rows, two global replay rows checked. Independently recalculated all 24 interval endpoints from reported SE and t quantile: maximum discrepancy 0. All delete-tip fits succeeded and n(n−1)/2 pair counts match. This checks the aggregate, not an independent source-record refit. Initial run 48251204909 completed its model calculation but failed artifact upload because of mismatched output paths; the corrected workflow changed only that path, and produced the verified artifact. Neither a new data set nor two independent ecological tests.

## Support and results
Global cohort 157822 records / 242 accepted taxa / 29161 pairs. Both raw global correlations and fixed count-adjusted correlations reproduced to <1e-8: HDR Jaccard .1490516391 -> .05179155566; probability density overlap .1432583419 -> .05276054024. QMC sparse-pair RMSE .0036490913, two-bank mean absolute difference .0037333397 (both pass .03 numerical gate). Seven source keys ambiguous under strict mapping; no key collisions. Exclude C. vulgare outgroup from NA and exclude ambiguous/infraspecific concepts rather than graft tips.

| Panel | Original tree tips | Matched taxa | Records | Singleton taxa | >=40 records | Pairs |
|---|---:|---:|---:|---:|---:|---:|
| North America, published nuclear | 63 | 41 | 24790 | 0 | 26 | 820 |
| Japan, 176-locus public-read reconstruction | 40 | 12 | 553 | 4 | 3 | 66 |

| Panel / trait metric | Raw r [conditional 95% interval] | Count adjusted | Count+geography+patristic adjusted |
|---|---|---|---|
| NA HDR Jaccard | .142539 [.016469,.268609] | .151832 [.000668,.302996] | .115144 [-.014869,.245157] |
| NA density overlap | .185690 [.047868,.323512] | .196015 [.026824,.365206] | .121267 [-.007704,.250238] |
| Japan HDR Jaccard | -.032159 [-.334463,.270146] | -.096695 [-.544671,.351280] | -.016455 [-.541583,.508673] |
| Japan density overlap | -.054104 [-.484642,.376435] | -.064544 [-.494161,.365074] | -.031607 [-.516056,.452841] |

All four jointly adjusted intervals include zero. The NA point directions remain positive, Japan is poorly resolved; no direct difference test or equivalence claim. Geography is log1p(expected cross-location RMS chord distance/100 km), not a full geography field. Patristic distance is a pair covariate, not a phylogenetic covariance model or reconstruction of independent evolutionary shifts. Conditional delete-tip uncertainty is not calibrated for all dependence. No new p values. The two authentic panels have different branch length units and were not joined. Japan is EAzami's 176-locus reconstruction, not the unavailable exact Moreyra 350-locus tree. Current trait data overlap with global R1; not an independent replication. Coverage in the Japanese panel is especially sparse. The result does not establish adaptive convergence or adaptive radiation.

## R1 scientific adoption / stop
The scientific question is whether climate corresponds to present-day multivariate phenotype resemblance and differentiation at regional and among-taxon levels, in a genus with documented rapid radiations. The strongest existing regional evidence is V14.3 5-degree geography-matched within-taxon contrast −.261277 [−.413929,−.108704] Holm12=.0143 (distance lower among climate analogues); the fixed 32.1-km V16.8 regional observed contrast +.106800 [.049902,.186535] supports conditional resemblance, but not independence from geography. Do not conflate these statistics or treat them as independent studies. The among-taxon primary descriptive evidence is V18 full-range distribution overlap on all 242 taxa, count-adjusted partial r .051792 for HDR and .052761 for density (both Holm2 .00089532 in the original modeled-block conditional audit). The new molecular panels constrain evolutionary interpretation rather than replace the global estimand. The result is small and not a general evolutionary law.

Preserve the scale-dependent/contrary results: PR191 unrestricted continuous-location R1 no adjusted support (0/21 evaluable); PR194 latent mean field joint within posterior .031686 vs matched simulated null .031459; V19 continuous local KDE overlap gain within +.001800 [−.004569,.008643], among −.002036 [−.010070,.005950]. These estimands differ; they limit generality rather than prove absence of climate structuring. R1's region-level and whole-range components are complementary, not evidence that a single scale or method is universally superior.

Manuscript-facing claim: substantial observed regional trait variation lies within taxa; some broad regional comparisons show climatic resemblance beyond geographic matching, while whole-range climate and phenotypic overlap are weakly positively associated. Strong cross-lineage convergence beyond geography and phylogenetic distance remains unresolved. Existing rapid-radiation phylogenies and EAzami historical orientation changes are context, not proof that climate caused adaptive radiation. Avoid forcing convergence versus radiation into a binary alternative.

Freeze this supplementary audit. No more pair/threshold/grid/model search to recover significance. A full global phylogenetic test would require the missing exact tree or a separately documented adequate molecular reconstruction and a genuine evolutionary null; do not fill missing tips artificially. R2–4, all frozen results, original manuscripts, main and EAzami unchanged. 
