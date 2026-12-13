# Direct regional four-cell interactions and identical-environment controls — verified 2026-12-13

## Completed design and validation
Frozen c0646960; all eight species × 500-km component/nested TDWG3 × depth32/64 settings, all-date and recent period panels, executed in the previously authenticated protected S2 head/climate workspace, pinned numerical libraries numpy2.5.5/pandas2.3.3/scipy1.18.1/sklearn1.10.0. Original geographic labels, folds, donor/target sampling, 32-tree RFF forest and thresholds unchanged. Prior same-head regional aggregate ZIP SHA256 20a776b69e65165bc424c4815be8ccba6f95fb2cf9d4640a691aa540c0759ce6 (84 CRCs); exact common-cohort coverage/folds and all same-period directed pair support rechecked. 321350 replay checks max1.776e-15 plus220 component checks; 773613 independent output arithmetic checks max2.082e-16. Source-free synthetic tests pass four-cell algebra, pair reversal, same-environment three-model contrast, and missing block interval. No new predictors, source acquisitions, threshold relaxation, images, or stage labels.

684 mutually supported unordered same-period regional-pair cases (113 cross-range,213 native within-range,358 introduced within-range);19430 pair support failures. 254 matched three-model cases,6361 failures. Counts sum settings, periods, depth and repeated labels, not independent replicates. 38304 pair result rows,14224 triple result rows,26729 support rows. Both median/head models on identical common-head records and support, record/observer weighting, raw and common-donor-prior sensitivity, all6 tail endpoints and mean absolute six-tail J. Intervals conditional on fixed fits/weights:399 synchronized union-of-5-degree-block resamples, >=8 distinct blocks per target environment, >=95% valid draws. All fine TDWG pair and triple cases lack this interval support. Broad components have14/19 pair intervals and one triple interval; the sole broad triple CV high-chroma absolute-excess interval [-.039797,.015178] crosses zero.

## Direct comparison of reciprocal interactions
A/B two training regions and their evaluation environments. J=(BB−BA)−(AB−AA). Cross pair native A, introduced B. Same pair direction is invariant under swapping both model and environment. Primary raw J; common-prior sensitivity applies the mean two-donor calibration prior to both models on both environments within each fold. This is not target-specific prior correction or a causal decomposition. J here measures environment-composition and model-response contrast, not error or fitness. Pair target support and fold composition vary.

CV high20_chroma, same-head observer, nested TDWG3 all-date, same unordered labels at both depths:
|Pair category|Common pairs|Mean signed J32 /64 (pp)|Mean abs J32 /64 (pp)|Same signed direction both depths|
|---|---:|---:|---:|---:|
|cross range|12|−.8431/−.5033|2.2544/2.8445|8|
|introduced within|35|−.3894/+.3694|2.8636/2.3133|18|
|native within|12|−.2064/+.4696|1.7873/1.5380|7|

Thus the pooled positive global J +4.564–5.610pp is not uniformly reproduced across bilateral regional pairs. These are different supported target compositions and regional donor models, so not a significance test against the pooled J.

Equal counterpart-label mean abs J within each focal target, followed by equal focal-label mean on labels common to both depths, CV all-date:
|Focal range|Labels|Raw cross minus within abs J32/64 (pp)|Common-prior cross minus within32/64 (pp)|
|---|---:|---:|---:|
|introduced|5|+.718/+1.006|−.142/−.906|
|native|4|+.542/+2.318|−.640/+.543|

Raw comparison looks positive on these focal labels. Common-prior direction does not persist (0/5 introduced and0/4 native labels positive at both depths). No independent focal-label interval. Do not equate prior sensitivity with proof that all difference is baseline prevalence.

## Stronger same-environment three-model control
For each supported cross pair A,B and third donor C sharing A or B's range, use exactly the same A/B target records and joint climate support for all three donors. Compare |J_AB| versus |J_AC| for native C or |J_CB| for introduced C, both using B minus A environmental contrast. Common-three-prior sensitivity fixes mean donor calibration priors in each fold across both target environments. C's own environment is NOT evaluated; this is a matched model-contrast control, not a full independent reciprocal transplant. Alternative C labels equal within A/B pair, then A/B pairs equal. Exact same C labels across depth is the strict sensitivity (actual records may differ between depths).

CV high-chroma, all-date fine-region, same-head observer, exact C identity:
|Reference C|Common A/B pairs|Exact common triples|Raw absolute-excess32/64 (pp)|Common-prior absolute-excess32/64 (pp)|
|---|---:|---:|---:|---:|
|introduced|10|18|−.0410/+.6233|−.5334/+.0276|
|native|11|16|−.2171/−.3355|−.1089/−.1031|

No consistent positive boundary-specific response interaction; exact C labels do not fix sparse target block support. Other endpoints/species retained: CA six-tail raw focal means positive at both depths on3 labels per range, but same-environment controls and common-prior results are heterogeneous and no fine-region intervals. CV six-tail common-prior same-environment native-reference exact-C mean+.2413/+.3026pp; introduced reference −.1697/+.0770pp. Do not promote these descriptive sparse differences as a robust general introduction-boundary effect.

## Disposition
Retain the pooled same-capitulum CV environmental response difference, which survives observer/depth choices, and the pooled within-observation chroma variance result. Do not claim that the introduction boundary generates a uniquely large response change beyond ordinary regional differences: the prior loss-based test and the new direct J control both fail to establish that specificity. Failure is not equivalence or absence of evolutionary change. The next single question is whether pooled J persists when source and target regional composition are balanced, and which geographic components contribute to the pooled signal; no further predictor search or arbitrary support relaxation. Main and manuscript unchanged.

Aggregate-only deliverable azami_regional_four_cell_verified.zip SHA256 e787fc5b5ab12da9d9fd63df1a3a667d57288a287089306112a84af5e52d127b,52 ZIP members, all CRCs pass. Executed regional_four_cell.py SHA256 6b037097447a9a2469e823821c8f91731962d37757a60f01e623c4bedad25d49; audit_four_cell.py 5e43b0588a1bd0b03cb4b843a10c9e829e9e54a521d1e25676d6eba6b9a59528; test_four_cell.py ff76bf8bb66ad29e443f39a1fcfa8bd80a1bae0d93a3ec4985da49fa58c1157e; audit receipt ffe2421d11688bcf962aa2991314670110d0bcb6b60a52525078c0a9e3deab80. Includes scripts, eight receipts, full pair/triple support outcomes, all representations/priors/weights, common-label and exact-C summaries. Requires previous authorized protected workspace to refit; no individual data, photos, decrypted climate arrays or keys included.
