# Part II — completed invasion-distance results and audit (2026-12-08)

## Provenance and successful replay
- Stage 1 run [47853779534](https://github.com/zuizui0223/azami/actions/runs/47853779534), commit cc58672449386db86fa5aff642fc64c2d87414c7, artifact 16076100350 (9111 bytes), downloaded SHA256 70499c8af76c7ada8ebe9140f5fbf4e8e3ba6f82fe901dd4e89c0dfcb2f222ed exactly matches GitHub digest; ZIP CRC passed. All 32 model slots, 24 estimated; eight southern CA slots not estimable. Independent aggregate audit: Holm recomputation max difference 2.28e-15; hemisphere/destination/pooled counts and low-tail difference arithmetic agree. CA and CV original pair counts 30/146, low-chroma .184361→.113461 and .202579→.108681, kept observations 813/167 and 2188/2071; exact replay gates passed. Classification-only sensitivity recreates the former CV discrepancy (.108438; 2070 novel retained), demonstrating cohort correction rather than relaxed tolerance. All existing results unchanged.
- Stage 2 run [47853336786](https://github.com/zuizui0223/azami/actions/runs/47853336786), commit b104c8b26c96d1267eb149bd1c254da8b843d8ce, artifact 16074437839 (2967 bytes), SHA256 21e5c272508c9a84f71f5b652f76d43f18302fbeb101ed0fd6db6a0054e7a2c8 matches digest; CRC passed. Original CA/CV native–introduced pair counts and chroma width gates passed (19.501175→21.247900, 34.502965→39.495894). 22 region rows, 24 support-bin rows, two replay rows; independent aggregate verification of counts and pooled signed/RMS means from hemisphere summaries. No new stage 2 p-values. This is not independent replication or raw-data reproduction outside authorized runner.

## Stage 1: nearest observed native distance, climate-neighbor phenotype reference
Within-destination model, separate species, all or southern classified cells; two within-region centered and scaled predictors (log1p nearest observed native km, nearest standardized 5-axis climate distance); joint RMS of trait SD deviations relative to mean phenotype of 5 climate-nearest native cells.

| Species/scope | Cells/blocks/regions | Geographic beta [pointwise 95% interval] | Climate beta [pointwise 95% interval] | Geographic Holm32 |
|---|---|---|---|---|
| CA all | 792/11/2 | -.02438 [-.07155,.02280] | -.00594 [-.08683,.07495] | 1 |
| CA south | 0/0/0 retained by region gate (52 classified southern cells exist) | not estimable | not estimable | NA |
| CV all | 1118/30/6 | .03967 [-.02637,.10571] | .01994 [-.02021,.06009] | 1 |
| CV south | 248/10/3 | -.1022365813 [-.15363,-.05084] | -.0011790358 [-.10142,.09906] | .04766747 |

CV south geo SE .0227207948, unadjusted P .0014896085, 10/10 leave-one-block-out slopes negative; climate P .97935. Exactly one of 32 planned slots supported by Holm (other results retained). Signed chroma slope -.22250, raw P=.02642, Holm=.76615, not supported. CA all outline slopes nominal P=.0159/.0154, Holm=.47819/.47819, not supported. South CV geographic effect is **exploratory and near the multiplicity threshold**. A negative slope is lower deviation from climate-neighbor current native trait medians with greater distance to the nearest sampled native cell within broad destinations; NOT evidence of directional evolutionary change, greater distance from historical founder population, a proven hemisphere difference, or climatic convergence process. Shared native references, ten blocks and region influence require audit. No implication that climate has no effect (reference constructed by climate).

## Stage 1: regional redistribution
Counts are original classified 1-degree cells (not individuals/lineages); geographic bins are not political borders or independent introductions.
| Species / scope | Analogous / novel cells | Geographic pairs | Low chroma frequency in matched analogous→novel cells |
|---|---:|---:|---|
| CA north | 781/20 | 20 | 15.15→6.77% |
| CA south | 42/10 | 10 | 25.00→20.50% |
| CV north | 711/159 | 139 | 20.65→11.21% |
| CV south | 220/31 | 7 | 12.43→4.11% |
| CV central NA proxy | 194/39 | 34 | 18.90→10.13% |
| CV other NA | 506/109 | 98 | 20.82→10.90% |
| CV Australia window | 125/5 | 5 | 12.22→2.86% |
| CV southern South America | 18/22 | 0 within-bin | unavailable |
| CV southern Africa | 76/2 | 2 | suppressed, sparse |
| CV NZ window | 1/1 | 0 | unavailable |
| CA NZ window | 26/9 | 9 | 22.22→21.54% |

CV north and south paired low-tail deficits similar descriptively (-9.44 vs -8.32 percentage points), but southern pairs only 7/146 (4.8%) in 4 blocks, Australia 5 of 7. No hemisphere interaction or replicated route-specific significance. Southern South America CV has substantial novel climate occupancy (22/40 classified cells) but no within-bin original geographic pairs; cannot infer its low-tail shift from pooled estimates. CA south mostly 10 pairs (2 blocks). Region labels as operational windows, not genetic lineages. Northern CV accounts for 139/146 pairs, so prior pooled result is predominantly northern. Unmatched all-cell frequencies are not substitutes for matched contrasts.

## Stage 2: distance between actual matched climatic analogues
One-to-one original five-axis climate matches, unchanged. Geographic km between 1-degree grid centers. RMS phenotype differences in native trait cell SD units; distinct reference and estimand from Stage 1, descriptive only.
| Species/scope | Pairs | Native/introduced blocks | Median geographic km | Median climate RMS | Mean trait RMS |
|---|---:|---:|---:|---:|---:|
| CA north | 419 | 20/13 | 8088 | .4413 | 1.1253 |
| CA south | 38 | 5/4 | 19081 | .4548 | .8407 |
| CV north | 275 | 12/12 | 8309 | .4457 | 1.1436 |
| CV south | 63 | 4/8 | 16233 | .4415 | 1.0874 |
| CA Australia | 11 | 2/1 | 17458 | .4643 | .7595 |
| CA NZ | 24 | 5/1 | 19279 | .4313 | .9229 |
| CV Australia | 44 | 3/4 | 17016 | .4481 | 1.0743 |
| CV southern Africa | 18 | 4/3 | 7912 | .3946 | 1.0616 |

The southern climate-analogue pairs are geographically more separated yet no greater mean trait difference in these descriptive summaries. Signed shifts differ: CA north/south chroma +.070/+ .239, angle +.019/-.131, outline -.061/+.159; CV north/south chroma +.180/-.066, angle +.165/-.312, outline -.022/+.272. This is compatible with differing trait redistribution, not proof of greater convergence. Geographic-climatic joint common support bins (minimum 5 each): CA 0/12; CV 1/12 (5000–10000 km, climate RMS .30–.519615: 212 north, 14 south). Therefore no credible general adjusted north–south contrast from these paired data; do not extrapolate into nonoverlap. CA southern supports few blocks and CV NZ (1) and S America (0) have sparse/absent climate matches. Regional composition differs strongly.

## Targeted robustness audit fixed after seeing Stage 1 result
New script v143_part2_south_distance_audit.py and workflow v143-part2-south-distance-audit.yml; exact CV cohort, low-chroma and southern coefficient/SE replay gates. One focal endpoint, no additional endpoint search. Same 248-cell/10-block/3-region cohort. Full-sample within-region scaling for destination omissions and per-destination slopes; hypothetical west/east European reference distance alternatives (standardize each alternative within destinations); k=1,10,20 climate-nearest phenotype reference with original trait SD; omit each native 20° block (recompute both distances and k=5 reference holding original scaling, aggregate only); north descriptive slope on its own scale (not interaction). All 1024 restricted Rademacher wild cluster bootstrap-t patterns for original geographic coefficient (approximate conditional small-cluster sensitivity, not exact randomization; display raw P and conservative 32x comparison, do not replace Holm32 or call independent confirmation). Sparse regional estimates descriptive. No changes to earlier code/result files, manuscript, poster or main. New robustness estimates pending verified execution. Distinguish current sampled range, climate analogue and actual historical source distance; genetic origin not established for southern destinations.

## Regional interpretation and robustness execution repair
Reopened both verified aggregate ZIPs; source hashes and CRCs agree. Southern CV all-cell descriptive contrasts are heterogeneous: Australia-window (125 analogous/5 novel cells) BIO15 medians 26.9/56.35, joint-supported low-chroma .220417/.028571, mean RMS deviation from climate-nearest native reference .851182/1.392305; southern South America (18/22) BIO15 16.3/76.55, low-chroma .195437/.194369, joint RMS 1.176202/.776602. These are unmatched all-cell contrasts; different local compositions and reference climates, no test of differences or attribution to climate. South America novel cells span two 20° blocks, analogous cells one, with zero original within-bin pairs. Australia novel 5 cells/15 observations, two blocks. Do not interpret regional patterns as replicated selection or evidence of a shared rainfall mechanism.

For original matched CV pairs, derived middle-three-quintile share (1 minus low and high shares; not an additional test): central NA 58.988→62.170%, other NA 54.769→60.302%, Australia 72.222→94.286%. Australia low and high tails both decrease (12.222→2.857%, 15.556→2.857%), mean paired chroma median change −.0104 C*; this is *not* a directional shift to high chroma. North American central/other high tails increase 22.109→27.701%, 24.415→28.794%, mean paired chroma median change +3.308/+4.966 C*. Australia is 5/7 southern matched pairs, with only 15 eligible retained novel observations. This contrast cautions against equating low-tail reduction with a common directional selection mechanism. No new p-values. Suppressed small destination summaries remain suppressed.

Robustness run 47855114245 failed after successful source restoration and source-free fit test, at species(): local novel-tail array b shadowed the imported module b. No sensitivity result produced. Corrected module alias to base; added bytecode/local-scope regression assertions and callable check. Exact baseline expected betas and SEs verified directly against the downloaded original models.csv; no change to replay thresholds, models or endpoints. Repair commit b78d62649e5e939539df11204674039ac4925e66, [run 47856592660](https://github.com/zuizui0223/azami/actions/runs/47856592660) initiated; sensitivity results pending. The previously successful Stage 1 and Stage 2 results stand unchanged. No new models until this audit is resolved.

## Completed cell-level robustness audit; observation-level analysis supersedes as active question
Run [47856592660](https://github.com/zuizui0223/azami/actions/runs/47856592660), artifact 16077260188 (2551 bytes), SHA256 e518f1352c36ad0c4dc0d933caf856b07e1db3c7b6ae32e6bb83c7eacdc65d50 matches downloaded ZIP; CRC passed. Exact baseline coefficient and SE replay passed. Geographic coefficients: omit Africa -.106109, omit Australia -.063219, omit South America -.127118; destination-only Africa -.131176, Australia -.130034, South America +.321055 (SE .428227; very uncertain). Hypothetical west/east European reference -.089833/-.116929; climate-reference k1/10/20 -.125593/-.111508/-.099633. Native block leave-one-out: 13/13 estimated, all negative, range -.116902 to -.092269. North-only descriptive slope +.052892 (SE .034979, separate predictor scale). Wild cluster bootstrap-t (all 1024 Rademacher patterns) P=.03515625, conservative 32× sensitivity=1.0. Original Holm32 result unchanged; directional stability does not establish robust adjusted significance. No direct hemisphere slope contrast or proof of evolutionary convergence. South America differs descriptively and is imprecise. User requested observation-level analysis rather than geographic aggregation. The cell analysis is retained as a distinct estimand/sensitivity, not a replacement for raw results. The new raw workflow reconstructs the fixed original climate boundary, uses all eligible observations with no geographic-cell thinning or aggregation for phenotype inference, and accounts for spatial and observer dependence. See PART2_RAW_OBSERVATION_DESIGN_20261208.md, [run 47857744530](https://github.com/zuizui0223/azami/actions/runs/47857744530). No raw estimates until successful artifact verification.
