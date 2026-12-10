# Annual record-only regional displacement patterns (2026-12-10 JST)

Author wants annual climate, equal observation weights, simple pattern first, no observer balancing or month model. Audit of the pinned original code: v143_part2_raw_observations.py blob 09f291f4802fbd5753f2fbd204363fbc8a12cbcd, eligible(f) checks finite five annual climate/three trait columns and angle [0,180]; part2_bee_discontinuity_transfer.cohort invokes this rule, not the monthly exposure. Monthly exposure appended afterward, and PR218 required complete exposures on the same cohort. Original all-wild source (native_introduced_opportunity.py blob c87eec5f34b2312a8c9469f971c630221751db5e) selects focal taxa and valid wild native/introduced status, asserts complete observer IDs, not a filter on observer counts or dates; 297622 census and 161089 joint eligible records. Removing month from the analysis does not create a larger cohort. Do not confuse all-wild census with trait-eligible cohort. Earlier regional support requires >=20 records and >=10 observers, so historical A contains one fewer CV introduced region (76 rather than record-only potential77). No new raw-data access or claim of independently relaxed source eligibility. No estimated values for that extra region.

[Run 48525730861](https://github.com/zuizui0223/azami/actions/runs/48525730861), job149079829211 SUCCESS. Code416f068, workflowfdfe51f. A and T original aggregate archives downloaded, SHA256 and CRC validated, COMPLETE receipts. All available 211 annual/trait TDWG3 paired full-record comparisons (127 introduced and 84 native controls), no equal-observer-depth gate; 201 regional comparisons for six prior signed tail frequencies, whose inherited eligibility remains. New aggregate artifact 16394273510 API SHA256 20e7446658e9f0c3be7a52b6732579fb092c717f3b76b3e5f5a0adebc9b85c4c, size14164; actual successful logs read, new archive not independently reopened. No new model or p values.

## Pattern 1: regional distribution dissimilarity

All differences TV = 1 minus KDE overlap; same original 3D native-scaled annual/trait kernel representations.

| Species | Comparison | Regions | Spearman rho of climate TV and trait TV | Mean climate TV | Mean trait TV | Climate TV range |
|---|---|---:|---:|---:|---:|---|
| CA | native leave-region-out |45|.721871|.765049|.137095|.482829–.997001|
| CA | introduced vs all native |51|.202896|.894672|.135267|.712334–.986666|
| CV | native leave-region-out |39|.509109|.721687|.143193|.476839–.974818|
| CV | introduced vs all native |76|.117867|.874911|.163480|.581878–.996966|

Both species have weaker rank association in introduced region comparisons. All four correlations positive; do not label negative convergence. Climate TV range is more restricted in introduced groups, reference definitions differ and reused records/unequal depth/geography confound the contrast; descriptive, not statistical evidence of a change in correlation.

Fixed climate-TV bins of width .2, retaining empty bins and all paired ranges. In high-displacement bin [.8,1] mean trait TV CA intro .140375 (44), native .184149 (19); CV intro .168563 (57), native .192736 (10). Mean climate TV CA .914039/.915218, CV .923103/.890463. In [.6,.8) CA .103156 (7)/.111744 (18), CV .148066 (18)/.141184 (20). In [.4,.6) CV .151204 (1)/.092607 (9); no CA introduced. Lower bins empty. Not exact climate matching, not a monotonic directional change for all bins. High-displacement bin demonstrates broadly shared floral distributions even at large climate differences, with smaller observed floral differences than the corresponding native controls on average in both species; cannot establish convergence or equal responses.

## Pattern 2: signed tail frequency changes and climate displacement

| Species / tail | Mean introduced minus native pp | Negative/positive regions | Spearman rho with annual climate TV (signed) | rho with absolute frequency change |
|---|---:|---|---:|---:|
| CA low chroma |-2.139|36/14|-.1972|+.3187|
| CA high chroma |-.285|26/24|+.1533|+.0658|
| CA low angle |-3.411|42/8|-.0357|+.0180|
| CA high outline |-2.767|45/5|+.0312|+.1339|
| CV low chroma |-4.469|62/12|-.0121|+.0196|
| CV high chroma |+4.943|17/57|-.4379|-.4513|
| CV high angle |-.651|41/33|-.4072|+.3041|
| CV high outline |-.576|41/33|-.3752|+.0865|

All six tails, both comparisons, both species retained in tail_associations.csv. Do not select only favorable endpoint for inference. CA pooled high-chroma positive (+.8557 pp) is NOT a common regional increase; equal-region mean is negative (-.285 pp). Low chroma reduction common direction across both species, stronger in CV, but CV low-chroma reduction essentially unrelated to the magnitude of annual climatic displacement, and high-chroma enrichment is smaller at larger displacement. Thus annual data support a frequency redistribution pattern rather than a simple claim that climate novelty increasingly selects higher chroma. Previous local climate rarity metric is a different estimand. Regional controls not independent, no sampling intervals or multiplicity-adjusted inference, no trait-level physiology/selection. No external trait analysis, revised R1–R4, new model, manuscript or main changes.
