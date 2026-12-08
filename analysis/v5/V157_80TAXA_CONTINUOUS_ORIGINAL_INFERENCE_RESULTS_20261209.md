# V15.7 — executed original-inference bridge on the unified 80-taxon regional support

## Executed design and replay
Authenticated source recovery: climate-only run 48144715137, artifact 16207542289 (SHA256 98b11bcae30ed4e7715f7e047f535c8585c393de838dab258868449181534232). The local original metadata and required observation/head archive members passed checksum and membership checks. Original 313350 native observations and 157822 eligible legacy observations recovered; 1255791 unique head rows, 395257 complete heads, 155209 same-head observations and 224051 photos; domain medians and usable counts reproduced. Initial direct compressed head CSV parse timed out; extracting the verified member and reading its needed columns succeeded. Exact original observation order restored. All 184 V15.2 regional point estimates replayed (max error 1.39e-16). Original 1-degree three- and five-axis among-taxon permutation P and excess values and both focal five-axis R2 bootstrap intervals reproduced. All 24 draws qualified for every reported comparison.

80 eligible taxa/153496 same-head observations; 7183 regional centers, 24 x up-to-8 distinct regional anchors, historical occupied 1-degree cells allocate centers only, continuous Gaussian great-circle aggregation of both climate and traits, h=32.09923159127022 km. Same V15.2 source, scales, anchors, eligibility and point masks. No bandwidth search or change to the phenotype/region definition. Five-axis and matched three-axis comparisons retained. 499 intact phenotype-vector permutations and 499 taxon-node multinomial bootstrap replicates. Within null exchanges full usable regional vectors within taxon with a shared map across draws; among null exchanges sampled valid regional vectors within each taxon and draw with a shared map across taxon pairs. Conditional exchangeability is not spatially calibrated; overlapping kernels, source uncertainty and observation bias remain. New Holm family is the two joint scopes per width/representation/comparison, with a separate six-marginal family, NOT original Holm across two grains. R2 percentile intervals pointwise.

## Results for 80 taxa
| Axes | R1 scope | Fixed legacy label excess / Holm | Reclassified common group excess / Holm | Contributing taxa fixed / reclassified |
|---|---|---|---|---|
| 3 | within | .067034 / .004 | .109496 / .004 | 67 / 64 |
| 3 | among | .032972 / .006 | .031058 / .012 | 75 / 74 |
| 5 | within | .096528 / .004 | .132387 / .004 | 69 / 68 |
| 5 | among | -.003023 / .848 | -.028539 / .090 | 67 / 63 |

| Axes | R2 endpoint | Fixed legacy pairs beta [95%] | Reclassified pairs beta [95%] |
|---|---|---|---|
| 3 | annual rain-angle | .076899 [-.020096,.181974] | .077302 [-.024238,.183682] |
| 5 | annual rain-angle | .011948 [-.078413,.107001] | .009734 [-.086135,.108349] |
| 5 | BIO15-chroma | .187585 [.035094,.330302] | .188736 [.027175,.331585] |

Preserve both directions. Original three-axis among-taxon resemblance is retained under the unified regional support and the historical null; adding seasonal variables changes analogue membership and the eligible comparison pairs, so the five-axis result is not interchangeable. No evidence of differentiation merely from negative point estimates. Annual rain-angle does not retain pointwise interval support in the 80-taxon regional design even under taxon-only resampling, whereas BIO15-chroma does. V15.2 source-refit sensitivity and V14.3 original analyses remain valid records of their distinct estimands, not alternative specifications to choose by significance. No claim of causal adaptation or evolutionary convergence. Part II and manuscript unchanged.

## Reproducibility
Aggregate-only package azami_v157_80taxa_continuous_inference.zip, 87686 bytes, SHA256 5bb8e2582211e17541b33311fd066d509d4792a0f9e5a2329d17e3cdbff2322d, ZIP CRC verified. All 144 R1 and 216 R2 aggregate rows, support, receipt, executed code, V15.2 reference and dependencies included. Primary script SHA256 c3010909d3641d2b53c75a6dd1fbe9478675ba17c35e31113c9f7db9c7120ebc. Reproduction requires authenticated private inputs; no private source rows, IDs, coordinates, keys, or prepared matrices included. All results retained regardless of significance. No new model tuning for recovery of annual-rain support.
