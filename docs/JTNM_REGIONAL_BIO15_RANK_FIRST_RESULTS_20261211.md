# Regional conditional rank-first dependence — verified completion and support decomposition (2026-12-11 JST)

## Execution and verification
Frozen design85015b7b, implementation52d19950, workflow9fb60af7. [Run48717682433](https://github.com/zuizui0223/azami/actions/runs/48717682433), job149756122868 SUCCESS. Original numerical tests, authorized source restoration, immutable benchmarks, empirical comparison, cleanup and inventory passed. Actual downloaded ZIP16490130116 SHA256 98b387377f4294ccf0513053c9dd0ad57fd54b8ceca3585fe6f2f7abc0103541, all seven CRCs pass. COMPLETE161089 records,201 regions,402 regional rows (400 complete),1600 resamples,16 scope summaries,446 matched pair rows (223 assignments across 12 separate scope/rule comparisons, both support labels),192 matched summary rows,4 whole-range replays. Maximum projection error6.34788e-11, limiting rank atom mass0; whole-range replay max absolute2.91038e-11 including ESS. Two native CV ESS20 rows explicitly fail support: GRC (43 records) and TUR (42 records). All124 introduced regions have estimates under both support rules.

Local audit reopened actual original PR234, whole rank-first, prior regional continuous climate and new regional rank ZIPs; all19 member CRCs and four SHA256 values verified. Reconstructed target counts, support identities, all 1600 resample contrasts, all four endpoints and summary identities, deterministic matching assignments, 446 matched rows and 192 summaries and omission extrema. Max serialized identity error4.44089e-16. Audit initially requested a reference_records column not present in PR234; corrected to verify the archived target counts, without changing any scientific estimate or roster. No independent source refit. Actual executed audit_regional_rank.py SHA256 77b9f66ce8a2c89e27061411ae46c17b3308f2e43c2ecacddd9963c4906c859a. Five derived CSV/JSON files byte-identical on second execution. Local regional_rank_audit.zip SHA256 dfb0e3368ca0093f823e77de778fae3aff0c49925a5a179d62b55dd34c9402af, all CRCs pass. Derived support decomposition96 rows, crosswalk402 rows, geographic context16 rows. All same-cohort descriptive, no new significance claims.

## 1. Regional dependence is strongly depth-dependent
Same original annual BIO15 and equal-record measures (no new local availability correction); fixed rank-first estimator K32, h=.10. Reference full native for introduced, remaining native for native LOO. ESS20 restricts individual climate slices, not biological population support. Equal-region estimates:

|Species/scope|Complete ESS20|Joint TV all common|Joint TV ESS20|Record-count-weighted ESS20 joint TV|512-resample excess ESS20|
|---|---:|---:|---:|---:|---:|
|CA native LOO|40/40|.169820|.155536|.066378|.080653|
|CA North America|46/46|.169706|.165586|.093237|.085594|
|CA other|4/4|.227170|.219093|.147230|.124125|
|CV native LOO|35/37|.179018|.155407|.083107|.077446|
|CV North America|57/57|.199124|.195736|.124889|.108547|
|CV other|17/17|.232137|.208383|.143834|.116613|

The 512-draw empirical-resample excess is the between-distance minus mean of within-arm distances, not a bias-corrected estimator or an independent biological reference. It remains positive in all four resamples in CV74/74 introduced AND35/35 supported native regions. Spearman rank correlation of actual original target record counts with full rank-first TV, ESS20: CA introduced -.912457/native -.967212, CV introduced -.896368/native -.950133. Corresponding resample-excess associations -.907703/-.972278 CA, -.895701/-.946351 CV. Native/introduced depth associations are similar. This strong sensitivity cannot be removed by drawing 512 observations with replacement from already sparse empirical supports. Record-count weighting changes estimands; these differences do not establish that all structure is sampling noise.

## 2. Matched native context and sensitivity to roster
Use previous fixed assignment rules with BIO15 overlap caliper .05 and optional log2 target count ratio <=1; assignments fixed across outcomes and support. Table below gives joint TV contrast (introduced minus native LOO) in the count-matched rule, in percentage points. No p-values or independent introductions.

|Species/scope|All-common pairs|ESS20 complete|All common contrast (pp)|ESS20 contrast (pp)|ESS20 median (pp)|Positive ESS20 pairs|
|---|---:|---:|---:|---:|---:|---:|
|CA all introduced|21|21|-1.7071|-.4847|-.5060|8|
|CA North America|18|18|-2.4364|-.9426|-.5574|6|
|CA other|3|3|+2.6689|+2.2621|+.7750|2|
|CV all introduced|25|23|+.3890|+1.9038|+1.9447|14|
|CV North America|22|20|-.4638|+1.2988|-.0338|10|
|CV other|6|6|+2.3960|+2.0234|+2.1704|5|

The CV North American change from -.4638 to+1.2988 pp has two arithmetic components: removal of two paired native-control failures (DEL–GRC and OKL–TUR) changes the all-common estimate to +1.1887 pp on the same20 pairs, a +1.6525 pp roster effect (93.75% of total contrast change); restricting climate slices within those retained pairs adds only +.1101 pp. Original two excluded pairs have contrasts -19.9727/-14.0046 pp and native target counts43/42. The 512-resample excess contrast similarly changes -.6020→+.9058→+1.0189 pp (roster+1.5078/support+.1131 pp). CV all introduced all-common +.3890→+1.9001 on retained23→+1.9038 ESS20; positive count-matched difference there driven by roster. In CA North America no pairs lost, mean difference remains negative. Other CV has only six count-matched pairs, and climate-only comparison is negative all common (-5.4504 pp,10 pairs) and ESS20 (-1.4270 pp,9 complete). Neither stronger North American dependence redistribution nor a universal introduced excess is identified robustly. Keep all comparisons including low-support controls; do not selectively promote the positive retained-roster results. Even leave-one-pair-out extrema on the retained roster do not resolve exclusion sensitivity.

## 3. Connection to earlier regional chroma redistribution
Join all201 original regional keys to prior annual-PC3 continuous chroma comparisons (exact target counts, distinct climatic conditioning estimand). In CV North America rank-first joint TV vs signed common-PC3 chroma mean shift Spearman -.109347, resampling excess vs that shift -.105587, n57. All introduced CV -.140733/-.143665. Weak negative descriptive associations, no inferential intervals, no mechanistic independence. The strong North American signed chroma shift remains an established observation on its own shared climate support; it does not locate the largest dependence TV. Different measures and sample depth prevent claiming separate evolutionary processes. On ESS20 CV introduced mean conditional vs pooled rank TV .198641 vs .166451; difference .032190. CV North America .195736 vs .166200; outside NA .208383 vs .167294. Climate averaging can mask some conditional rank displacement, without proof of biological coupling change.

## Disposition
The whole-range rank-first result establishes differences between estimated contemporary photographic joint rank distributions at fixed resolution and climate measure. Regional comparison shows strong ordinary native geographic and record-depth sensitivity; not a robust demonstration of invasion-specific dependence changes or concentration in North America. Preserve the stronger marginal chroma findings, the distinct climate-occupancy structure and all prior source/measurement/support limits. Further improvement in biological identification would require genuinely comparable independent local records and/or calibrated phenotypes with independent source information; repeatedly resampling small observed supports or tuning rank kernels cannot establish these. Do not launch another arbitrary rank/SDM/climate search. No S1, external meta-analysis, observer/month weighting, Part I/main/manuscript edits.
