# Pooled same-head reciprocal response under regional composition balance — verified 2026-12-13

Frozen design2efa7795; all eight settings (2 species × 2 original weights × 2 original geographic schemes) completed in the authenticated protected S2 workspace with original pinned numerical libraries. Original common-head model baseline replay: four fits,1680 checks, maximum error3.629e-13; component checks220. Independent new aggregate checks66648, maximum error1.110e-13. No new predictors, thresholds, geographic folds, forest hyperparameters, raw data publication, main or manuscript changes.

Source eligibility fixed before fitting: >=100 common-head records, >=20 observers, >=8 distinct observers in each original donor structure/calibration partition. Eligible source regions N/I CA coarse1/1, nested9/11; CV coarse1/3, nested7/12. Compare full-source model, restricted-source ordinary weights, and equal-region source weights on the SAME restricted donor rows. Original climate support recomputed and intersected with previous support; target labels require >=32 records and >=8 observers. Compare original vs equal-region target weighting on same targets. Within-region observer weights count multi-region observers within each region. Fixed target weights and fitted forests in399 synchronized original20-degree union block draws (>=8 occupied blocks in EACH range and >=95% valid draws required; effective region masses can vary in draws). Pointwise conditional intervals, not regional population independence or refit uncertainty. Equal-depth subsampling not repeated in this new gate. All6 tails and9 moments retained.

## CV high-chroma J

Coarse matched target support20,920 native/19,052 introduced observations;1/3 target regions. All six rows use identical target observations. Percentage points:
|Source|Target weights|Observer|Record|
|---|---|---:|---:|
|full|original|5.3183|5.6727|
|full|equal region|1.8118|1.3355|
|restricted|original|5.7993|6.2680|
|restricted|equal region|1.7321|1.8469|
|balanced|original|4.5851|5.3134|
|balanced|equal region|.1081|.1172|

Fully balanced intervals observer[-3.5576,5.2156],record[-4.1018,6.7390]. Paired combined changes -5.2102[-7.1997,-.4513], -5.5555[-6.9915,-.1929]. Source restriction alone +.4810/+.5952pp, both intervals include zero; source balance vs identical restricted donor rows -1.2142[-2.6988,-.1233]/-.9546[-2.6334,-.0072] on original target weights. Source balance on equal targets -1.6240[-2.3512,-.4914]/-1.7297[-2.5631,-.5146]. Target-only balance on original bilateral support (after fixed target reporting gate) J +5.3362 -> +1.8251 and +5.6274 -> +1.2950; paired changes -3.5111[-4.8273,-.0410], -4.3325[-5.6128,-.1712]. Therefore reduced J is not merely source attrition.

Matched I001 North America17,603 records/95.84% observer target mass, I0021,415, I00734/29 observers. Equal target weighting gives each one third mass; source roster I001/I002/I003 differs from target roster I001/I002/I007, important support limitation. Fixed-fit balanced target leave-one-label-out excluding I007 J+2.1150/+1.5713pp; excluding I001 J-2.2465/-2.8165pp. Descriptive only. No equivalence or single-region causal claim.

Fine TDWG3 target-only original support21,546N/19,095I (31/45 labels): observer J5.3601 ->3.1346[.0862,4.7774], record5.6602 ->3.4334[-1.1002,5.6925]. Combined balanced fine support J1.9032/2.7063, but only808 introduced records (4.18% of prior19327 bilateral introduced),18,943 native; no interval by fixed block gate. Not a globally representative replication.

CV low-chroma environmental switches retained in coarse combined balance: E_N/E_I observer -2.926/-3.121pp, record -3.075/-3.647pp, all four conditional intervals negative. The earlier positive within-observation chroma variance source-model contrast does not persist in both evaluation environments: D_N observer+.043873[.022474,.069059], record+.030570[.007838,.066914]; D_I observer-.003915[-.048490,.060557],record+.013931[-.024055,.080607]. CA coarse source balance degenerate1/1; no robust balanced high-chroma J. All endpoints/negative findings preserved. Pooled CV high-chroma response is sensitive to geographical composition; neither previous nor new result demonstrates introduction-specific evolutionary change. Do not claim an exactly zero effect. Retain previous global conditional estimate with explicit support and composition, and ordinary region-control findings.

## Deliverable

Local aggregate-only azami_pooled_region_balance_verified.zip SHA256 c0060835d036fe2b2cc432ab1b5a2fb4d3d38d96aa63e41bb30e567d454ca8ec,55 CRC members pass. Executed pooled_region_balance.py SHA256 de568b659e582e9a416f7acd08f92b6bf64c484888bd0621d8ead12151387e93; audit_region_balance.py 7fc7bfdd7e9caa3646789c09a9353ed25f841ccf0453571f8dc9d4f9ae94f2a9; audit receipt c25c1b7648314dca202d4186d77cf05d5624f3ebf240c2b6be535f2b88664a2b. Output counts directional13248,regional_contribution24120,paired_changes960,variances3456,leave_one_target11940,source_regions678,target_regions740,source_weights2880,folds64. Exact previous helper scripts included; refit requires authenticated protected inputs not distributed here. No individual rows, locations, photographs, decrypted covariates or keys in bundle.