# Part II R4 — native-region calibration completed and verified (2026-12-10 JST)

Author asked to settle Part II before manuscript editing. Frozen design 8e03ffa11088de2a4c5d24685a575103b074216a; implementation 716c96f04793dd19fba08c9a7fded815b3f7c431; workflow 566641b04d931551cf21f46ca78cea6d18e92613; [run 48494767367](https://github.com/zuizui0223/azami/actions/runs/48494767367) SUCCESS. No new tuning, outcome-driven subset or manuscript edits.

## Verified execution and independent aggregate replay

Actual downloaded artifact16377071557 SHA256 02615e39ee78e2e775d924c4cf0e9a2370cae81139a21614944c73bd2bb866a2 matched API. Six ZIP members CRC pass. All 7839 regional endpoint rows,10452 draw rows,78 summary rows,468 omissions,278 support rows and COMPLETE receipt read. All expected region/weight/endpoint/draw keys unique and complete. Independently recomputed every summary (including native quantiles, below/above counts, signed means, ordering probability, disjoint-half counts) and every omission from regional CSV; maximum summary/omission error2.22e-16. Mean/variance/tail ranges valid; target-minus-reference and covariance-trace identities <=1.78e-15; mean/min/max of four original draws replay <=1.12e-15. Reopened original A ZIP16363638749 SHA256 ccac0c789d45929a450bc61c9acae19c936fd1442e47b3db16981947a3472e0f, seven CRCs pass. Exact 278 TDWG3 support rows match after using consistent string type for region/continent IDs (local first read inferred a different type for numeric continent codes; corrected only read dtype, no values changed). All603 region-weight rows match A's target counts and annual/monthly/trait overlap values to2.22e-16. Empirical workflow recomputed exact original depth16 trait TV, maximum error2.22e-16. These are source-run and independent aggregate verification, not independent raw data refitting or image validity.

| Species | Full joint cohort native/introduced | Eligible native/introduced regional groups | All-three-weight native/introduced groups | Target roster native/introduced |
|---|---|---|---|---|
|CA|45875/40577|45/51|40/50|45573/40471|
|CV|30560/44077|39/76|37/74|30392/43899|

Source161089; target roster160335 across 201 species-region/range units; not actual sample size of depth16 draws. 77 native leave-region-out and124 introduced comparisons on same roster. Every original region support row retained; no extra climate or historical selection. Target region minus full contemporary native reference for introduced; target native region minus remaining native range for native controls. Primary equal-depth four fixed paired draws (16 distinct observers per arm, no cross-arm observer reuse); full record/observer sensitivities. All scale/cutpoints from native full cohort; tails strictly below q20 or above q80. Full observer-half comparisons allow shared observers within an arm pair; global halves disjoint. No inference of independent introductions or ancestral phenotypes.

## All 13 fixed signed endpoint contrasts

Excess = equal-region mean of target-minus-reference contrasts in introduced regions minus corresponding mean in native leave-out regions. Means in native SD units, variances and trace in squared native SD units, frequencies in probability units. Each triple record/observer/depth16. These are descriptive estimates, not multiplicity-adjusted tests or causal effects.

| Endpoint | CA excess | CV excess |
|---|---|---|
|mean chroma|+.019225/+.036617/+.069785|+.156110/+.129990/+.185376|
|mean angle|+.029061/+.028519/+.066026|+.000688/+.027514/+.059365|
|mean projected outline|−.072586/−.062426/−.052598|−.002490/−.017272/−.006280|
|variance chroma|−.119683/−.086370/−.127338|+.066430/+.063254/+.042849|
|variance angle|−.114396/−.124547/−.041850|+.018173/+.010709/+.035502|
|variance projected outline|−.155803/−.105259/+.052915|+.014759/+.027238/−.036573|
|low chroma|−.023670/−.026885/−.049297|−.035320/−.023852/−.033784|
|low angle|−.029990/−.029400/−.027578|+.000082/−.010042/−.017948|
|low projected outline|+.007446/+.009363/+.015547|−.000708/+.007538/−.004856|
|high chroma|+.003636/+.011965/+.012344|+.052800/+.047422/+.056166|
|high angle|−.016537/−.015427/+.009687|+.005137/+.014041/+.026605|
|high projected outline|−.027689/−.026106/−.026172|−.003599/−.008706/−.000633|
|joint covariance trace|−.389882/−.316177/−.116273|+.099362/+.101201/+.041778|

### Robust descriptive direction and counterexamples

Only low-chroma frequency has the same direction in BOTH species in all three weights AND all the fixed separate TDWG1-category omissions. CA range of omission point estimates across weights −.162891 to−.017740; CV−.070903 to−.010134. These are NOT confidence intervals. At depth16 the mean native/introduced target-minus-reference low-chroma shifts are CA +.041797/−.007500, CV+.005490/−.028294. Thus excess−4.9297/−3.3784 percentage points is not a 4.93/3.38 pp before-after decline, nor the raw fraction of low-chroma records. Pairwise empirical P(introduced shift > native shift), half ties, .3365/.3813; 11/50 CA and4/74 CV below the native empirical 5th percentile (above95th2/50 and0/74). Native quantile envelope descriptive, not a prediction interval. Both globally disjoint observer halves show negative target-minus-reference low-chroma shifts in CA18/50 and CV46/74; corresponding native controls11/40 and14/37. The common mean direction is not universal across regions.

For CA six endpoints (low chroma, low angle, high outline, mean outline, variance angle, trace) retain negative excess in all weights and omissions. For CV only low chroma meets this descriptive direction criterion; no other endpoint passes every omission and every weight. These counts are retrospective summaries of all fixed endpoints, not a new inferential decision rule. CV high-chroma and mean-chroma excesses positive under all three weights, but some full-weight omissions cross zero; depth16 omissions positive (high chroma .007303–.066127; mean chroma .031344–.280898). CV depth16 mean chroma 26/74 introduced regions above native empirical 95th percentile and1 below5th; high chroma15/74 above95th,4 below5th. These support a species-specific candidate, not a statistically resolved species interaction. CV high-outline effect close to zero after native calibration; don't generalize earlier broad destination sign repetition. CA high/low angle frequency changes not identical across weights; outline variance reverses under equal depth.

### Variation width is not the same as density displacement

CA mean covariance-trace excess negative across all three weights and fixed omissions, depth16−.116273 (omission−.124484 to−.021844). Native/introduced mean shifts−.247652/−.363925. The size attenuates with depth and the distribution itself is heterogeneous: medians native−.336221, introduced−.274983; P(intro>native)=.4635, only2/50 below native empirical5th percentile. Do NOT say typical introduced region has substantially smaller variation or a generalized bottleneck; evidence concerns mean contrast, with some outlying shifts and finite sampling. CV trace excess positive point estimates all three but omission intervals span zero (depth16−.361510 to+.196249); no robust expansion. CA angle variance excess negative all weights and omissions (depth16−.041850, omission−.102086 to−.013814), but P(intro>native)=.4600; no individual, genetic or across-population diversity inference.

## Scientific disposition of Part II — analysis only

R3: observed environmental displacement is much larger than measured phenotype displacement on identical sample/weight/scale comparisons. Native-calibrated TV context (e6747121) strengthens the descriptive evidence: with 16 observers per endpoint, introduced−native regional annual/month/trait TV CA+.137239/+.164898/−.007209, CV+.143681/+.186557/+.008268. All three weights retain the large environmental contrast; trait excess is small and CA weight-sensitive. Not equivalence, matched climate contrast, independent evolutionary replication or fundamental niche tolerance. Earlier C exact common smoothed phenotype standardization is a diagnostic of this distributional asymmetry, not an independent second discovery (high overlap mathematically limits how much it can remove). Preserve original R3 geometry and background/transfer sensitivities as separate estimands.

R4: sharing observed repertoire does not imply identical frequency/variance. Against ordinary contemporary native regional variation, the two taxa show a common mean depletion of low-chroma photographic observations, with species-specific distributional structure (CA lower mean total/angle variance; CV upward chroma tendency, regional omission sensitivity). No general convergence, selection, founder effect, universal distributional contraction, causal climate response or species effect established. The original regional Stability/core95 local R4 remains a different fixed comparison: CV low-chroma direction not robust to two-way uncertainty, CA unresolved; do not substitute or conceal it. Prior local response transfer failures and small climate-conditioned associations retained. Relative mean shifts, ranks, native envelopes and omission sensitivity are descriptive, not inference controlling geographic/environmental differences; shared native references, unequal regions, detection, floral sex/stage, lighting and phenotype validity remain.

Recent temporal hierarchy and seasonal record-month transfer (PR232) are distinct completed contextual diagnostics. Long-term historical PR230 case studies remain supplementary, not a primary cohort filter. No evidence that the frequency contrast arose in time after introduction. No additional ecological outcome-search model, threshold tuning or geographic narrowing needed to close this particular question. Independent biological measurement/sex/stage validity and actual source/population history remain unresolved; these are limits on interpretation, not reasons to report new unverified mechanisms. This closes the fixed scientific comparison, not author approval of a new manuscript structure. No manuscript, figures, original frozen estimators, main merge, private archive or original R1–R4 modification.
