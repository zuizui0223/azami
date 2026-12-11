# Regional rank-first validation — checkpoint (2026-12-11 JST)

Continuation after completed whole-range rank-first result1815281b. The actual PR234 regional ZIP16377071557 (SHA256 02615e39ee78e2e775d924c4cf0e9a2370cae81139a21614944c73bd2bb866a2, six CRCs pass) and rank-first ZIP16486235986 (SHA256 1b576537093f24947a9485dc6d08566061ebc9f4772278e677a168cdaecc4f0c, three CRCs pass) were reopened in the local container. COMPLETE receipts161089 observations, 201 original regions and previous12/48 rank-first summary/resampling rows. This preflight is not a new rank result.

|Species/scope|Regions|Records|Median target records|Regions >=512 records|
|---|---:|---:|---:|---:|
|CA native LOO|40|45573|398.5|18|
|CA North America|46|39532|367|19|
|CA other introduced|4|939|119|1|
|CV native LOO|37|30392|384|14|
|CV North America|57|35950|230|18|
|CV other introduced|17|7949|409|5|

Only75/201 regions have at least512 actual records. The 512-draw empirical resamples cannot substitute for missing independent observations. Use original target record count and climate overlap for separate native-control matching.

Fixed [design85015b7b](https://github.com/zuizui0223/azami/blob/85015b7bd31680a14676435c0f04c2aa3a55ae8e/analysis/v5/JTNM_BIO15_REGIONAL_RANK_FIRST_DESIGN_20261211.md), [implementation52d19950](https://github.com/zuizui0223/azami/blob/52d1995044e502b153829c9d9677839d72ea5c69/analysis/v5/jtnm_regional_bio15_rank_first.py), workflow9fb60af7. Same prior rank-first core and original BIO15 climate kernel. Full-native reference for introduced regions; remaining-native reference for native LOO. Raw record weights; no new background correction. Both all-common/ESS20 comparisons, four fixed512 empirical resamples, conditional vs pooled rank TV. Outcome-blind maximum-cardinality BIO15 alpha caliper .05, additional log2 record-count ratio <=1 in the count-matched rule. Pair IDs fixed across all endpoints/supports; all outcomes retained. Previous whole-range raw rank TV, conditional ESS and climate masses, and all original603 regional trait mean/count endpoints replay before reporting. Expected402 regional rows,16 geographic summaries, up to1608 resampling rows,192 matched summary rows; no empirical values assumed.

[Run48717682433](https://github.com/zuizui0223/azami/actions/runs/48717682433), job149756122868 started, checkout/setup success, dependencies in progress at latest check; synthetic and empirical steps not yet verified. Original authorized source restoration and permissions unchanged, stop on refusal. No duplicated run, no new model/trait bandwidth, S1/external taxa/meta-analysis, Part I/main/manuscript edits. The regional test cannot establish independent introductions, historical sources, selection, or genetic dependence change.