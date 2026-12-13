# Same-capitulum regional reciprocal-transfer controls — verified results (2026-12-13)

## Fixed design and completed calculation
Continuation of the full same-head reciprocal result 45a3991e, design aaea5c89. Reused PR309 regional evaluator conventions (blob f1e4f1650324573b55bbcac924b0a1f47ae00777), the previously authenticated exact S2 ordered roster and sealed original climate arrays, original per-observation medians and head embeddings/fractions, and the pinned numerical libraries numpy2.5.5/pandas2.3.3/scipy1.18.1/scikit-learn1.10.0. No new predictor, threshold, radius, source or model search. All eight empirical settings finished: two species × original 500km components or nested TDWG3 × donor depth32/64, each all-date and recent2018–21/2022–25 panels. Original full geographic labels retained; common-head observations158587 (CA45428 native/40177 introduced, CV29909/43073), original full161089. The same sampled donor structure, calibration and test observations and climate support are used for both common-head representations. The original 32-tree forest, one-degree spatial folds, independent observer partitions and donor-prior adjustment are unchanged. All6 tails and six-tail average, both weights, paired difference on common actual head truth; 399 target 5-degree block draws, only >=8 blocks receive pointwise intervals. 

All eight actual archived PR309 regional ZIPs hash/CRC checked against the fixed pins. The exact replay covers archived coverage, fold metadata including thresholds/fallback, pair-support counts and matched-category scores/intervals, not every individual-pair model score. All 1,403,319 equality/numeric checks pass; maximum numeric difference1.776e-15. Independent new paired aggregate checks163588, max1.334e-16, all pass. Original/full versus common-head support:

|Scope|Scored ordered pairs|Cross-range scored ordered pairs|Scored target-category cases|Cross-vs-within same-period cases|
|---|---:|---:|---:|---:|
|Original full|4588|1030|710|298|
|Common head|4580|997|699|290|

Cases are counts summed over species, scheme, depth, period; not independent populations or observations. Unsupported cases retained. The original PR309 counts for all twelve jobs additionally include four literature-anchor settings not repeated here. 

## Primary question: extra introduction-boundary transfer penalty
Brier difference = mean prior-adjusted cross-range donor loss minus mean prior-adjusted within-range other-region donor loss, evaluated on identical supported target records at each depth and representation. For empirical fractional head truth, expected head Brier differences equal squared-error differences (common Bernoulli term cancels). Positive means more difficult cross-boundary transfer. Equal target-label means of nested TDWG3 common labels at both depths, observer weights. Target labels intersect across depths, not identical records between depths; no pooled independent regional interval. These are not the global four-cell J interaction.

| Species | Panel | Target range | Endpoint | Common target labels | Mean32 | Mean64 | Positive both | Negative both | Opposite |
|---|---|---|---|---:|---:|---:|---:|---:|---:|
| CV | all | introduced | high chroma |14|+.000196|+.000825|5|2|7|
| CV | all | native | high chroma |9|-.000206|-.000503|1|4|4|
| CV | recent | introduced | high chroma |7|-.000611|+.000060|0|2|5|
| CV | recent | native | high chroma |10|+.000574|+.000995|6|1|3|
| CV | all | introduced | six tails |14|+.000094|+.000008|4|5|5|
| CV | all | native | six tails |9|+.000489|-.000233|2|1|6|
| CA | all | introduced | six tails |10|-.000172|+.000017|1|5|4|
| CA | all | native | six tails |15|-.000175|+.000456|5|4|6|

For CV all-date introduced high-chroma common14 labels, only one at depth32 has >=8 blocks (interval includes zero), none at depth64. North America component 11 labels means +.000482/+.001591; other 3 (NSW,VIC,CPP) -.000852/-.001982. Descriptive geographic heterogeneity, not a regional meta-analytic test or proof of North America effect. Previous observation-median full-cohort results +.000911/+.000148 on14 common labels; on the new matched common-head sampling and actual head truth, median models +.001680/+.000286, head models+.000196/+.000825. All matched labels remain but 7/14 signs flip across depth for head model; paired-change mean32-.001483/mean64+.000538. No robust extra cross-boundary prediction penalty beyond ordinary regional turnover. The coarse components produce few within-range eligible controls (CV all-date only2 common introduced target labels, CA only1); their positive six-tail point means are not independent corroboration of universal invasion specificity. 

## Space versus recent period
For recent panels, other-space same-period loss minus same-space other-period loss (six-tail mean, observer, common nested TDWG3 target labels):
| Species/target range | Common labels | Depth32 | Depth64 |
|---|---:|---:|---:|
|CA native|11|+.000354|-.000516|
|CA introduced|19|+.000106|+.000262|
|CV native|10|+.000161|+.000438|
|CV introduced|18|+.000115|+.000570|
7/8 positive descriptive means, but individual label signs vary and intervals scarce. The previous observation-median eight positive means are not universally reproduced after changing the outcome. No consistent extra loss for changing both period and space, and no inference about time since introduction.

## Scientific disposition and next gate
Retain the global paired same-head result: pooled CV introduced-model high-chroma response to introduced target environment is positive across all three methods, native-model response uncertain, descriptive J +4.564 to +5.610 percentage points, two of three pointwise intervals exclude zero. The current regional result measures transfer LOSS specificity, not a direct test that the global J exceeds ordinary regional four-cell interactions. Hence support for source-dependent photographic phenotype distributions is retained, but an introduction-specific evolutionary interpretation is not justified. Do not assert absence/equivalence of a cross-boundary effect; category composition, geographic distances and limited common target block support constrain inference. Next fixed question: construct reciprocal regional four-cell J on mutually supported targets with matched depth and target labels, compare its magnitude to within-range reciprocal regional controls rather than infer J from Brier loss. No new predictor search or stage/sex inference. Main and manuscript unchanged.

## Verified deliverable
Aggregate-only local ZIP azami_same_head_regional_control_verified.zip (84 members, all CRCs pass), SHA256 20a776b69e65165bc424c4815be8ccba6f95fb2cf9d4640a691aa540c0759ce6. Executed regional_control.py SHA256 81ca3bfef10f4abf2ae23c04cece304fb2e2b4adedbe213023d011ca0f0122d1; audit_regional.py 574104f3b9ac09d7402fa70f49bc57f086af4f0fb0275b49ad7dcfaf22457f37; audit_receipt.json 9d19deeaa5e412d804b4154a577cd8722a589caf2417bf2da68b719cb24b40e0. All eight receipts, original and common coverage/folds/pair-support/category outputs, all endpoints and common-depth label details included. Reproduction scripts require prior authorized private local inputs; none included in deliverable. No decrypted covariates, source photos, individual identities or private key exported.
