# Part II: verified fixed-record-depth results and topic decision (2026-12-14 JST)

## Decision

The climatic-organization lag narrative is not adopted as the current manuscript's central claim. The lower introduced-range climate–phenotype association in PR327 does not retain its direction under PR328's fixed-record-depth sensitivity. This is a topic-adoption decision based on the completed robustness gate, not rejection of a temporal-lag hypothesis by a preregistered test. The proposed observer-matched, geographically calibrated lower-5% MI decision has not been executed.

The two-space framing remains: occupied climate and floral repertoire describe different aspects of redistribution; conditional diversity describes how observations are distributed within that repertoire. The reproducible positive result is higher within-climate diversity in introduced C. vulgare under equal record depth. It is not generalized to C. arvense, genetic diversity, local adaptation, or all introduced species. No new partition, predictor, or estimator is selected to recover the lag claim.

## Provenance and completed checks

- PR328 source commit: `4c482f14d981a65e1ac21b5ccd2c8f620924fbbc`.
- [Run 49105226843](https://github.com/zuizui0223/azami/actions/runs/49105226843): completed, success.
- Actual artifact 16672598917, `jtnm-trait-diversity-depth-global-aggregate`: SHA256 `9cf1a386bd06f389875b48b8c3dfb356cef8c6672c5f26c6871bdc8c69f53fcf`; both ZIP members passed CRC.
- Prior PR327 artifact 16670504896: SHA256 `e7b536d43f0a908f09b3236419034b04f9ef6a2ad9ce2d052b46dabfbd971bec`; ZIP CRC passed.
- The existing authenticated-receipt/legacy-output verifier completed locally: `PASS PR327 legacy and equal-depth aggregate replay 308644`. All 192 cases and 480 original summaries were retained. The source receipt links to the original 161089-observation roster; this is not the effective sample size of each depth-standardized comparison.
- The fixed-depth helper and trait-diversity helper match Git blobs `3f3e31a6999a809151002816f17b2de3ef08bb27` and `73008e92f1463a54fe0a0a41c46b645bb3b935d0`.
- The companion independent aggregate audit produces 4,320 joint rows, 18 pooled summary rows and 36 observer-half summary rows with `analysis/v5/audit_jtnm_diversity_depth_20261214.py`. The preserved numerical fields match exactly; the maximum arithmetic identity error is 7.11e-15. This verifies aggregate arithmetic, roster, support and provenance. Cell-level state counts are absent from the export, so the local audit does not independently recompute the underlying rarefaction from raw observations.

## Results on the existing four-way support

Use the original pooled panel (`observer_panel=all`, `support=four_way`) of introduced-versus-native comparisons. There are 48 dependent specifications per species: two climate representations, two resolutions, two backgrounds, two observation weights and three availability measures. They are sensitivity specifications, not 48 independent populations. Trait states remain the native q20/q80 classification of chroma, angle and outline.

A difference in MI is expressed in natural-log units:
`delta_I = H_beta_target - H_beta_reference = log(D1_beta_target / D1_beta_reference)`.
The percentage change in D1 beta is not the percentage change in MI.

### Equal-depth results

Alpha columns use all 48 specifications. MI columns use only specifications with at least two retained climate cells; at depth 100, each species has 12 single-cell specifications, which remain in the full output but are ineligible for MI interpretation.

|Species|Records per climate cell|D1 alpha median change (%)|Alpha positive|MI-eligible specifications|Median delta I (nat)|MI positive / negative|
|---|---:|---:|---:|---:|---:|---:|
|C. arvense|20|-1.2596|13/48|48|+0.002588|30 / 18|
|C. arvense|50|+0.3679|25/48|48|-0.001280|16 / 32|
|C. arvense|100|+1.0669|28/48|36|-0.003596|12 / 24|
|C. vulgare|20|+5.0056|48/48|48|+0.019883|48 / 0|
|C. vulgare|50|+6.6838|48/48|48|+0.006098|46 / 2|
|C. vulgare|100|+6.4147|48/48|36|+0.004256|36 / 0|

C. vulgare D1 gamma remains positive in all 48 specifications at each depth, with medians +6.7176%, +7.6082%, and +7.4026%, respectively. Do not compare the three depth medians as a depth-response trend: deeper gates change the retained climate support.

At depth 20 the retained support and common mass exactly match PR327. Across the 48 specifications, common mass ranges from 0.022250 to 0.476300 for C. arvense and from 0.050851 to 0.722105 for C. vulgare. At higher depths the support loss is retained in the full tables. At depth 100, 12 specifications per species retain only one climate cell; their zero MI is structural, not evidence of homogeneous selection or lack of a biological climate association.

### Separate weighting from record depth

These are medians of joint delta I on the same depth-20 support. The second row uses the unweighted positive-weight record roster, but retains the same common climate weights. The third applies nonreplacement rarefaction to that roster.

|Conditional composition|C. arvense delta I (nat)|C. vulgare delta I (nat)|
|---|---:|---:|
|Original weighted, full roster|-0.023128|-0.039265|
|Unweighted, full roster|-0.015942|-0.030593|
|Unweighted, fixed 20 records|+0.002588|+0.019883|

Thus the reversal cannot be described solely as a change from weighted to unweighted conditional composition. Equally, rarefaction is not an unbiased correction of population MI. The helper calculates the exact finite-roster expectation of plug-in H_alpha and the Monte Carlo expectation of plug-in H_beta. Reported D1 values exponentiate these expected entropies; they are not arithmetic expectations of draw-specific D1 diversity. Both state frequencies and unseen/rare states affect finite-depth entropy.

For an explicit existing specification (`full_WCVP / record / D1_PC3 / PC3 / coarse`, C. vulgare), unweighted full-roster MI is 0.015322 nat in native and 0.014562 in introduced observations. At depth 20 it is 0.505000 and 0.525001 nat. This large change of the estimator's level is a reason not to interpret positive rarefied MI differences as stronger biological climatic filtering.

### Observer-panel sensitivity

The original global observer split is retained; record-depth standardization does not equalize observers. At depth 20, C. vulgare alpha is positive in all 48 specifications in both halves; MI is positive in 44/48 and 48/48. At depths 50 and 100, alpha is positive in 47/48 in half 0 and 48/48 in half 1. C. arvense remains mixed. The 256 resampling draws and their Monte Carlo standard errors are numerical integration summaries, not ecological replicates or biological confidence intervals.

## Correction to the proposed decision rule

The separate 2026-12-13 Japanese one-page draft proposed 20 observers per cell, retained mass at least 20%, at least three introduced regions and at least 20 native pseudo-regions. Those were new proposal values, not established settings of PR328.

PR328 samples 20/50/100 distinct records per retained cell. PR301's regional calibration instead uses 16 distinct observers per comparison arm, eight from each original observer half, with one record per observer and four draws; its estimand is reciprocal conditional TV, not MI. Neither is the unexecuted lower-5% geographic MI decision.

The draft is retained verbatim as historical text with a dated status note. The current outcome is not retroactively presented as failing its planned test. The three-way geographic record-depth comparison described in the earlier PR328 checkpoint is a separate estimand and is not run as a rescue test for this narrative.

A future geographic MI comparison would additionally require identical climate cells and weights within each comparison. If the common weights change with each native control, one introduced MI value cannot be ranked against a single collection of differently weighted native MI values as though they form an exchangeable null distribution. That methodological issue remains separate from the topic decision made here.

## Manuscript handoff

Proposed result sentence:

> After equalizing the number of photographic records within climatic strata, introduced C. vulgare retained higher observed multivariate floral diversity within strata. Climatic differentiation did not show a consistent decrease under this standardization.

Use Part I for the distribution of floral variation and its climate associations, R3 for occupied-climate versus trait-repertoire comparisons, and R4 for changes in composition and within-climate diversity. Retain the contrasting C. arvense case. Static photographic associations do not identify temporal recovery, a reset at introduction, genetic sorting, plasticity, fitness or invasion advantage. Existing manuscript and adopted Part I results are not changed by this evidence report.

Sources: [design reset](https://github.com/zuizui0223/azami/blob/f457ef0e5d30f0c8c5fdd4d83cbfc2bb8b03dead/docs/PART2_CLIMATIC_TRAIT_DIVERSITY_DESIGN_RESET_20261213.md), [depth helper](https://github.com/zuizui0223/azami/blob/4c482f14d981a65e1ac21b5ccd2c8f620924fbbc/analysis/v5/jtnm_diversity_depth.py), [regional design](https://github.com/zuizui0223/azami/blob/9d240dceff858614b3c294d41c2b4f4ef5bd0748/docs/JTNM_REGIONAL_NATIVE_CALIBRATION_DESIGN_20261213.md), and [prior geographic checkpoint](https://github.com/zuizui0223/azami/pull/328#issuecomment-7671680993).

