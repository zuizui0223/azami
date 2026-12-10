# Part II — phenotype-specific participation in climatic displacement
2026-12-10. Author explicitly redirected work to Part II, not S1. This is a new deterministic inverse-conditioning reanalysis of the same PR241 aggregates, not independent replication or a new fit of the original observations.
## Execution
Original ZIP 16381680855 SHA256 1781289d828125eaccadc39f1478e2d4ba94c74d3e07e659eb34f855fe3a0681, all 8 CRCs pass, 161089 original observations, 215 comparisons, 2580 geometry draws, 33540 effect draws. Code dacf8a77, exact executed local/repository Git blob 231990b76cdbe0eb0a13a2f4c5454f4114f14cde. Source-free tests pass independent and separated categories and absent-state handling. All 46440 state draws / 15480 trait draws, 23220 consolidated state rows / 7740 trait rows retained. Maximum original shared-joint probability replay error 7.44e-14. Six consolidated state rows have undefined conditional excess probability, retained as missing. Both full weights and depth16, all original domains/groups retained. No new climate model, prediction or raw source restoration.
## Interpretation
For each original low/middle/high phenotype state t (native strict q20/q80 boundaries), define alpha as the common climate probability mass and X as the complementary excess component. P_r(X|t) = (1-alpha) P_r(t|X) / P_r(t). This is probabilistic mass allocation to the excess component of the observed climate density, not the probability of a historically new climate, nor a physiological niche or an actual individual's expansion.
Whole-range target, annual PC3, record weight, percentages:
| Species | Trait | Low | Middle | High | Overall |
|---|---|---:|---:|---:|---:|
| CA | angle |75.2498|75.0654|75.5808|75.1983|
| CA | chroma |75.8602|75.1082|74.8651|75.1983|
| CA | outline |75.5684|74.9634|75.5774|75.1983|
| CV | angle |61.3958|62.3388|61.3657|61.9532|
| CV | chroma |61.9032|63.3206|58.8954|61.9532|
| CV | outline |61.8401|62.4628|60.5601|61.9532|
The largest pooled within-trait spread is CV chroma, 4.4252 percentage points record and 4.1063 observer. CV full high-chroma frequency .199902 native to .257980 introduced; introduced excess composition .245247, below introduced full .257980. Low chroma .200000 native to .159267 introduced and .159138 introduced excess. Increased overall high-chroma frequency is therefore not evidence of concentration in annual climatic excess. Do not generalize to prior photographed-month contrasts or infer selection.
## Regional tendency and ceiling check
All original 50 CA and 74 CV introduced TDWG3 groups, target annual domain; average within-trait max-minus-min conditional participation, over traits and regions:
| Species | record | observer |
|---|---:|---:|
| CA | .01640 | .01769 |
| CV | .01467 | .01606 |
In 44/50 CA and 64/74 CV groups all three traits' defined state ranges are <=.05 under both weights. The 5 pp threshold is illustrative retrospective reporting, not a biological or statistical equivalence threshold. Maximum regional spread .123559 CA and .118074 CV across the two weights. Retain regional exceptions.
A large excess fraction can mechanically compress conditional participation differences. Exact identity TV(p(T|X),p(T))=alpha TV(p(T|X),p(T|shared)). After reporting the latter without the alpha multiplier, equal-region/trait means are CA .03109/.03193 and CV .03297/.03674 (record/observer); native leave-out references CA .03569/.04170, CV .03188/.03710. Thus no universal reduction versus native controls is established. Full-weight introduced regional shared/excess composition TV remains small on average but exceptions are substantial. Native split references and native regional controls are not matched for geography/support. All pooled depth16 comparisons flagged low ESS; conditional ranges increase with sparse sampling; do not claim depth-insensitive effects. Full-weight regional flags retained. No p-values, no significance or equivalence claim, no actual availability standardization in this specific PR241 analysis. Distinguish v0.2 D1 common-availability results and continuous phenotype PR228 (verified ZIPs; supported geometry covers only 41% of CA introduced anchor mass).
## Scientific conclusion and next distinct test
Observed climatic excess mass is broadly distributed across the original single-trait tail categories in the full-observation comparison; this does not identify their full conditional climate distributions, joint phenotype combinations, adaptive tolerance or causal expansion. Direct next test, if warranted: estimate breadth, displacement and overlap for these fixed native trait tails and their joint combinations under the exact D1 common-availability measure; absent states retained as unsupported, no new thresholds. This remains unexecuted. Part I is not advanced here. Main/manuscript unchanged.
Reproduce: python analysis/v5/jtnm_part2_participation.py --self-test; then --source PATH_TO_VERIFIED_PR241_ZIP --out AGGREGATE_DIR.
Local ZIP jtnm-part2-phenotype-participation.zip SHA256 7e5eeeb8245cf4826fdd530545dd60527addb3c25dc64fd49cad2dbb7c760d35, 7 members CRC checked.
