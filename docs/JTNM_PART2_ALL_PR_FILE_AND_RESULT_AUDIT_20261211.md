# Part II 関連PR変更ファイル監査・実測結果更新（2026-12-11）
## Scope and limitations
Follow-up to JTNM_PART2_ALL_PR_SCOPE_AUDIT_20261211.md. Refetched all-state owner PR listing: 268 unique PRs through #271; new #270 and #271 both explicitly concern Part I. #271 was fetched directly at ff0cf641; bee-link support audit only, no new Part II result. The previous 88 Part II/shared-provenance/manuscript candidate PRs were each queried with paginated changed-filename listing: 88/88 successful, 2339 changed-path entries (overlap across stacked PRs, NOT distinct files). Inspected newly discovered primary result reports and selected historical reports, including #144/146/161/180/183/229/236/246/255/257/261; all prior evidence remains in original reports. This is metadata/file-list coverage and targeted result-level audit, NOT a reread of every file or every CSV in all 88 PRs, and NOT an independent raw-data refit. No new source restoration or permission change. No Part I, main, manuscript or frozen estimator change.
Major error in previous chat/status: #246 body retains historical input-blocked text, but actual committed empirical results exist. Correct the status based on files, successful job records and original published aggregate artifacts, not the outdated PR body. Also #224 outcome is archived in #229, not its own PR body/head. Do not treat older pending notes as current.
## 1. Completed original S2 hierarchical rainfall interaction — correction
Exact report at 4d9734190d89874dd7091939110adf9edff55ac7/docs/JTNM_PART2_RAIN_HIERARCHICAL_EMPIRICAL_RESULTS_20261211.md. Both runs48705898034 and48711685562 successful, private cleanup and aggregate uploads succeeded. Actual posterior ZIPs 16483696770 and16486589622 opened in this turn, SHA256/CRC verified. Both empirical_fit=true, aggregate_only=true; original161089 records, 6 endpoints x5 settings, each90 interaction/540 derivative/180 reversal summaries. Independent interval ordering and sign-complement checks passed. Across the two runs max interaction median difference6.479e-13, interval endpoints5.555e-12; derivatives1.645e-11, reversal probabilities exactly equal. Report notes auxiliary P(>0.1) near-zero negative roundoff; no scientific correction needed for medians/intervals/sign probabilities.
Primary direct range difference: CA chroma +.019323 [.010233,.028310], CV outline -.014969 [-.027875,-.002021]; these two credible interval directions retained across all5 settings per original report. CA chroma interaction native -.008946, intro+.010379. CV chroma difference+.009179 [-.004429,.022789]. CV introduced BIO15 derivative at native average seasonality and ~627/966mm rainfall -.023934/-.027007, both intervals negative. All25/25 supported introduced CV chroma derivative rows negative with CrI excluding zero. Joint positive low-rain / negative high-rain event .001667–.003067, not the old coarse-cell favorable direction. CA chroma interaction sign change does not imply simple-slope sign reversal. Model-conditional CrIs, geographic block intercepts, no observer RE, no multiplicity-adjusted family or exact 5D matching. Withdraw earlier “not executed” status and CV dry-side positive interaction as a primary interpretation; keep historical exploratory cell results separately.
## 2. High-chroma enrichment is strongest inside native climate core, not at breadth frontier
#246 exact reports JTNM_PART2_BREADTH_FREQUENCY_RESULTS_20261211.md and JTNM_PART2_NATIVE_DENSITY_BANDS_RESULTS_20261211.md, actual v0.3 states and density bands archives reopened. 108/108 CV hard joint-state breadth contrasts positive across four adjusted specifications. Within same angle-outline contexts low/middle/high trace increments decline with color level in all four settings; high-color mean trace increment27.17–43.24% below low. Rank relation across all27 states depends on weighting; don't claim universal negative coupling. High-chroma frequency nevertheless rises +5.8979–7.1195pp. New native HDR bands: CV high-chroma common-PC3 frequency differences core50 +8.5990–10.7524pp; ring50_95 +6.8996–7.6665; outside95 +4.9677–6.1232. Core+ring account for89.7530–90.4641% of positive within-band frequency component (independently recomputed). All four ordered core>ring>outside, identity error <=1.18e-16. Low color decreases core/ring but increases outside. Higher support floor makes full-target residual unresolved; keep that failure. Bands based on raw native density, not actual new climates or genetic transitions. These are stronger empirical evidence against descriptive enrichment restricted to novelty and preferential expansion of high-color states, not evidence against all ecological selection.
## 3. Temperature — normal seasonality versus actual interannual anomalies
#261 head 2738321fa003c372c60b8dffb4f682b464b2fcee: reopened signed5, geography, thermal extremes, life-stage, observer-FE repair, interannual and matched normal/anomaly result files. Actual signed-five and CRU matched-anomaly ZIPs verified. Regional signed5 CV chroma BIO4 +.084002 [.001466,.166538] record and+.083324 [.001375,.165272] observer. Continent-adjusted overall intervals include zero; North America57 stronger (+.171/.163), exploratory pointwise, not independent region inference. Winter/cold-deficit association attenuates after near-photo seasonal predictors, product and geography dependent. Observer fixed-effect convergence repair succeeded; CV within-pixel near-photo cold slope negative both native and introduced. Do not interpret warmer calendar months as actual warming response.
Matched CRU TS v4.10, 2001–2025, antecedent three completed months; 130960 primary records (CV intro34661), same source normal/anomaly, observer FE. CV introduced mean chroma normal slope +.021850 [.014008,.029692] / +.019364 [.009966,.028763] native SD/C (record/observer); anomaly -.008331/+.006112, intervals cross zero, direct mean timescale contrast unresolved. Middle-color frequency actual anomaly strict model +3.424565 [1.235358,5.613772] / +3.830795 [.721993,6.939598] pp/C, matched model +2.532065/+3.798112 vs normal+.822969/+.704587; direct anomaly-minus-normal positive both observer-FE weights, not without observer FE. Low-tail probability negative; high-tail pixel intervals unresolved. Lead contrast middle positive pointwise both weights, block interval crosses zero record. Not individual plasticity, secular warming, selection, or measured life-stage exposure. Pointwise exploratory estimates.
## 4. Geographic and continuous transport constraints
#255 head9fb60af7d8b089a0b9259e0cf4f1038fb6df273e: reopened single/multivariate continuous transport, original-variable alignment, regional replication, regional common climate, regional aggregation and continuous source mixture reports. Actual multivariate transport and regional common-climate ZIPs independently opened. CV minimum residual TV relative to baseline across eleven tested continuous domains93.3817%/92.4545% in two adjusted backgrounds; no fine exact five-dimensional identification. Region-wise shared annual-PC3 means positive CV59/74; North America48/57, +.207717 SD; outside North America+.040377 on mean common mass .049090; native LOO+.031314. Shared climate and count matched NA22 pair contrast+.186765. Do not generalize beyond region support. Full pooled versus region-wise overlap .380468 vs count-weighted .169962; resulting shared contribution not the same as pooled. Source mixture pooled moments compatible with contemporary native candidate mixtures, regional incompatibility depth-sensitive. #224 actual original run48459074083 both jobs success; #229 holds report PART2_FREQUENCY_COMPOSITION_DECOMPOSITION_RESULTS_20261210.md. Final strict common records CA2593/86452, CV532/74637; both fail inference gate, CV low-tail sign reverses on sparse support. This is evidence limitation, not "no effect."
## 5. Joint phenotype structure and older evidence
#236 headfd36bb6df0a6ee9f9904d69d908d47e93c2c2276: reopened continuous evidence lock, Stage B, independent support and joint-product/rank reports. Whole-range smoothed rank-first dependence TV positive, but regional rank audit (actual ZIP reopened) shows depth sensitivity: CV NA count-matched joint contrast -0.4638pp all common (22 pairs), +1.2988pp ESS20 (20 pairs), largely two dropped controls, not robust evidence of introduction-specific coupling. Marginal color shift remains stronger than inference about biological trait dependence. Cross-taxon Stage B 26-taxon internal holdout: adding total ITV worsened MSE, dividing into geographic components did not improve, not general evidence against ITV. Independent AusTraits support work feasibility only, no external invasion validation. 
Old #144 direct northern-American extreme rainfall versus other sites angle contrasts unsupported; #166 BIO05×RSDS exploratory CV chroma negative survives Holm separately with/without elevation; #170 direct range interaction0/80 Holm. #183 observed repertoire sharing persists under several contemporary European candidate references, but source-conditioned climate analogue support poor; CV regional chroma narrowing depends on novelty definition. #229 recent 2018–21/2022–25: geographical/monthly variation dominates joint between-stratum discrepancy, CV introduced period term inconsistent; not a historical invasion trajectory. #180 photo audit pilot still lacks human biological adjudication. #257/262 photo/head count adjustment retains CV chroma differences but actual stage/size/sex not resolved.
## 6. Actual aggregate checks in this turn
All nine files downloaded as existing published aggregate archives, actual local hashes matched pinned digests, all 34 ZIP members pass CRC. Selected scientific arithmetic and count checks above performed; for other reports use recorded source audit, not claim newly audited raw values.
|Artifact|Run|Contents|SHA256|Members|
|---|---|---|---|---:|
|16483696770|48705898034|rain original|4f7a75631226b854b9648959027c94e32b3de416e697f39de1f99b09272f7bb8|1|
|16486589622|48711685562|rain repeated|461fac4449d802d65f00080efa17b00b3a5ec2ec01d8b4cc5b3ce67fd1706af2|1|
|16482693921|48705366799|v0.3 state|b0a4a66079052ec857976f5e3dd07728c6c31260090bff649c9fe249f7578027|4|
|16486965998|48711685562|native density bands|0abee432de5b27bd1a1c5094d6c8b530a6e7ef53ba54dbcce2db82a547debbbb|2|
|16485756931|48710017840|matched thermal normal/anomaly|dd76db87e37a24e3ed4b4193b1b0023543fb550b2bdf38b831a5f73b348f196e|6|
|16424801365|48585087135|continuous multivariate transport|ec5ff74b2b505a79d1a740aac68723d9fe9782d7278b1d5ad2e5128158eaf488|3|
|16462600935|48658486596|regional common climate|cf661efe7f0c92e48e8c90a2e6a3bb2faea70496afbfba5edf8953f0b71bc4b1|3|
|16490130116|48717682433|regional rank-first|98b387377f4294ccf0513053c9dd0ad57fd54b8ceca3585fe6f2f7abc0103541|7|
|16478985002|48694387275|signed five-axis region|9c0b2d929c5ec24ee27ce5a1a360ac006795bc410e621f33661b69afaa7e460c|7|
## Updated scientific hierarchy
1. Most robust: extensive shared floral phenotype space amid climatic redistribution; all measured CV phenotype states broaden in conditional climate trace; geographic differentiation and BIO15 breadth both directions.
2. Frequency changes: CV high-chroma enrichment concentrated in common/native core climates and North America; high-color states have smaller breadth increases than low-color states. Distinguish global mean enrichment from local intermediate concentration and lower-tail frequency; no universal convergence.
3. Associations: climatic predictors matter in context. CV positive temperature seasonality and seasonal-normal associations, actual year anomaly middle-frequency enrichment without resolved mean effect; full S2 dry-side positive BIO15 hypothesis adverse. CA and CV differ in rainfall product endpoints; direct species interaction not tested. Continuous transport doesn't remove CV color differences, but fine support, source, and measurement limitations prevent causal attribution. 
Keep positive and negative results, do not revive unsupported dry-side mechanism, do not imply intrinsic biological tolerance or genetic adaptation. Update proposed figures/interpretation after author review; no changes made to adopted figures/manuscript.
## 7. Changed-path coverage ledger
All 88 previous candidates individually listed, count includes added/modified/deleted path entries and repeated stacked changes; paths only, not exhaustive reading of each file.
|PR|Changed paths|Head at listing|
|---:|---:|---|
|[#69](https://github.com/zuizui0223/azami/pull/69)|114|c335bdbbd58591c6140682733a29ed23d4607a24|
|[#84](https://github.com/zuizui0223/azami/pull/84)|12|ee1b47e8d1a4ae5c888eb57e3c3d5ff370a96a9a|
|[#142](https://github.com/zuizui0223/azami/pull/142)|23|4e7168b37284577011964cbac3a2fbab9291f13d|
|[#143](https://github.com/zuizui0223/azami/pull/143)|127|a7b870dc85475e9ad4d955269074f38e2e219c83|
|[#144](https://github.com/zuizui0223/azami/pull/144)|633|a686874188105158e6a98babb8e316b088db257b|
|[#145](https://github.com/zuizui0223/azami/pull/145)|4|1e3770b3c9a6b4054f1fe1aac0d39c88e06916ce|
|[#146](https://github.com/zuizui0223/azami/pull/146)|32|7e25e409d39a7e8bb8a1ce1043d6bbfd41b7d159|
|[#147](https://github.com/zuizui0223/azami/pull/147)|9|9477dac821a071fb6f6d9b63afd5d3539a5a0cf0|
|[#148](https://github.com/zuizui0223/azami/pull/148)|5|873af95101e97307a2a1ceba3d60d78c9e7d0765|
|[#149](https://github.com/zuizui0223/azami/pull/149)|229|51a24e3ce47125597501f77dc8426493fa8a43f1|
|[#150](https://github.com/zuizui0223/azami/pull/150)|9|4351b9533a0d6190e60025950e596a475ec545f6|
|[#151](https://github.com/zuizui0223/azami/pull/151)|21|7cc8b3024ddb4b8abdabd555256dcb75393dc392|
|[#152](https://github.com/zuizui0223/azami/pull/152)|9|7f40629703c816cad56b271df4e90c4d65d1af51|
|[#153](https://github.com/zuizui0223/azami/pull/153)|5|b81c1add46597d3d1c7cc5ef55df0ffbcee96753|
|[#154](https://github.com/zuizui0223/azami/pull/154)|7|8e2d5bb48ded845870b135b7f60f0671ce8f7040|
|[#155](https://github.com/zuizui0223/azami/pull/155)|9|3a1b18747a7f214bc7b61c3b18836a6ccc9ec818|
|[#156](https://github.com/zuizui0223/azami/pull/156)|10|ca3d5bce237515173067d7b9517a2385abb318c9|
|[#157](https://github.com/zuizui0223/azami/pull/157)|16|25033879c90d3b0372a2f23d4b194b36324c01de|
|[#158](https://github.com/zuizui0223/azami/pull/158)|6|2f43c2394b64808c57685238c4c70cd5c49cdff1|
|[#159](https://github.com/zuizui0223/azami/pull/159)|104|684d1fe9655ef33cc4a317aaeaf738a1f12772e9|
|[#161](https://github.com/zuizui0223/azami/pull/161)|5|b8388d6a74c5bcdb8b7314ed5b0b0d7780e29f5e|
|[#162](https://github.com/zuizui0223/azami/pull/162)|7|222bcdf861b078c6e3d657d54173eefb26c31cb2|
|[#163](https://github.com/zuizui0223/azami/pull/163)|7|ce2cc485b9db520e714c458868b3f5fed0965eeb|
|[#164](https://github.com/zuizui0223/azami/pull/164)|3|d2579cd406e130dadb212ffb467c80c0489a9744|
|[#165](https://github.com/zuizui0223/azami/pull/165)|6|8d8638aed08cfd9630b1a1be250d5deb5d34f892|
|[#166](https://github.com/zuizui0223/azami/pull/166)|15|f28b0727dc8401a5d81aef8ef83734fcd6ac2deb|
|[#168](https://github.com/zuizui0223/azami/pull/168)|9|0c52cfbb7e98ad8a628660728b7fdbdd643fb6ba|
|[#170](https://github.com/zuizui0223/azami/pull/170)|15|f22fcd8bf854ce134b0630a713fe90634c93c681|
|[#171](https://github.com/zuizui0223/azami/pull/171)|31|0f5d6fd564e2e3a56cf4d31f8b787ef2a3520b5d|
|[#172](https://github.com/zuizui0223/azami/pull/172)|2|5e335f7c088e8b4cb305a5cdfd14290204db9b22|
|[#173](https://github.com/zuizui0223/azami/pull/173)|32|aaf420ece6744a0200e9295b874f47281bb78df2|
|[#175](https://github.com/zuizui0223/azami/pull/175)|24|c2374e99e73174cbea2559aabe3a93803d1ab364|
|[#176](https://github.com/zuizui0223/azami/pull/176)|4|1d41599c76d4ef0bd8672c07bcd15179a312d227|
|[#177](https://github.com/zuizui0223/azami/pull/177)|6|afdbd1d12126f8b1663bbd8c1257736fc4f029ed|
|[#178](https://github.com/zuizui0223/azami/pull/178)|63|fc87b4b37c1c0b713e2b153bb7b7ac4bc95deeb9|
|[#179](https://github.com/zuizui0223/azami/pull/179)|5|519a1f86fb4f695caa66a718f48bbf925ba5ef34|
|[#180](https://github.com/zuizui0223/azami/pull/180)|1|973450262c420f6f6180e1b4b9606c7c1a0bce07|
|[#183](https://github.com/zuizui0223/azami/pull/183)|42|300bb4690825d3a0b1c3e14e4e7019c93c3b8860|
|[#184](https://github.com/zuizui0223/azami/pull/184)|4|6ccbfe2f42f3fa718d768c0f4a93d83143e22ead|
|[#198](https://github.com/zuizui0223/azami/pull/198)|79|d0068448c9bd605abf6be841974938023559e113|
|[#201](https://github.com/zuizui0223/azami/pull/201)|7|04f5b55047514551e6c1231f141f816e854f8ffd|
|[#213](https://github.com/zuizui0223/azami/pull/213)|4|259c2b0fb8db241689b99f5cb2c2c3f6ae8e6d93|
|[#214](https://github.com/zuizui0223/azami/pull/214)|4|eb9661e78b281bf5e9c149fefc6b554325398dac|
|[#215](https://github.com/zuizui0223/azami/pull/215)|6|f72f5e74bfa93fcb17c70225cec538a366d9ea23|
|[#216](https://github.com/zuizui0223/azami/pull/216)|6|fcc5d8fbebdf65fb8d15b72d1f5e7fab65afb1e9|
|[#218](https://github.com/zuizui0223/azami/pull/218)|76|3471c4400cd16b7d6b1733c248bab99e0314c3d2|
|[#219](https://github.com/zuizui0223/azami/pull/219)|5|aa4972cb1fd00212932ebfca3ab26aba811c78c7|
|[#220](https://github.com/zuizui0223/azami/pull/220)|5|c29b5bc8ca83b15274d932b9699eb72ad8e360b0|
|[#221](https://github.com/zuizui0223/azami/pull/221)|8|aea45029fb8c3a0708673608739d2f0d9cbf8b71|
|[#222](https://github.com/zuizui0223/azami/pull/222)|6|95bef5ee1e50bb9bed148871e8098669e965d711|
|[#223](https://github.com/zuizui0223/azami/pull/223)|4|a20ed7b80d661b04a56a4c0e0ac2e8e8e72b6351|
|[#224](https://github.com/zuizui0223/azami/pull/224)|4|8b1543000dbbdf4d84b9e585eb3194cecaec77f3|
|[#225](https://github.com/zuizui0223/azami/pull/225)|4|2a2d7b7fd5d9a5b2b787c6247a1da20db517f22a|
|[#226](https://github.com/zuizui0223/azami/pull/226)|4|11580dc0a83aed6240dc3a65b16efe34ce12f931|
|[#227](https://github.com/zuizui0223/azami/pull/227)|5|d721f6eb752310f0465e68d02ca3e6eeff5ac069|
|[#228](https://github.com/zuizui0223/azami/pull/228)|5|e40db40007525d3736de13519f8f9a964f8d5c3e|
|[#229](https://github.com/zuizui0223/azami/pull/229)|24|55463f8319bd42ab646a9d0b9d004b1fd545d1de|
|[#230](https://github.com/zuizui0223/azami/pull/230)|13|cc2d9d1215a012b500e916c349ead9ebab4832f6|
|[#231](https://github.com/zuizui0223/azami/pull/231)|7|e61a2777c040247d2136861ae24bd1efa10bce71|
|[#232](https://github.com/zuizui0223/azami/pull/232)|5|4364f760e96f1f915b8a095daea977e991e0e183|
|[#234](https://github.com/zuizui0223/azami/pull/234)|6|6a65e2a7d614cd72c15e2adac9c132cc77b46582|
|[#235](https://github.com/zuizui0223/azami/pull/235)|5|9c25477f14fd63483dccbc241036424b807273a1|
|[#236](https://github.com/zuizui0223/azami/pull/236)|77|fd36bb6df0a6ee9f9904d69d908d47e93c2c2276|
|[#237](https://github.com/zuizui0223/azami/pull/237)|4|7017db32533cd2bb482c5c51584ef9a095ffb110|
|[#239](https://github.com/zuizui0223/azami/pull/239)|4|bb875f9072ab3a50daa0c211b7f773543d38217d|
|[#240](https://github.com/zuizui0223/azami/pull/240)|5|44852cc4683ef6ab34ae66889edc30e8b69ea4df|
|[#241](https://github.com/zuizui0223/azami/pull/241)|8|86de9812831571221de6be8962e73e0976bbcd98|
|[#242](https://github.com/zuizui0223/azami/pull/242)|6|ce5387673f0f539d5c17a5fd29124fa7a9b3743d|
|[#243](https://github.com/zuizui0223/azami/pull/243)|5|1275abe7e327d05ebc941f6125d5873a1d33a2ae|
|[#244](https://github.com/zuizui0223/azami/pull/244)|3|dd154353d08258ad76a220d2f89ceba3a72cf6c6|
|[#245](https://github.com/zuizui0223/azami/pull/245)|5|980b963ff0d53a394f691161a852dc116a5b0aa4|
|[#246](https://github.com/zuizui0223/azami/pull/246)|105|4d9734190d89874dd7091939110adf9edff55ac7|
|[#247](https://github.com/zuizui0223/azami/pull/247)|3|da8d77be7a7a4bf8bd9d45114cdbfcb01f9030d9|
|[#248](https://github.com/zuizui0223/azami/pull/248)|5|730edad96999b344bc8f549131cab246971f3625|
|[#249](https://github.com/zuizui0223/azami/pull/249)|4|cdd25434c742d7c0ba229d23fe3f63f3e68382c7|
|[#250](https://github.com/zuizui0223/azami/pull/250)|4|25aad0a4edbd0efc5aecb66a08b4ee931bacf217|
|[#251](https://github.com/zuizui0223/azami/pull/251)|4|d2d1eb56e45986cb1afd021c3b70aadf7be6a326|
|[#252](https://github.com/zuizui0223/azami/pull/252)|4|03c9da353b4d9649e4f716bda6b0e41da9800bf4|
|[#253](https://github.com/zuizui0223/azami/pull/253)|8|b7a31b6c662c18370391b7c2153dd7fff6e42cc4|
|[#254](https://github.com/zuizui0223/azami/pull/254)|4|d8af63edae24a612bd0cd648919c5e9647118c04|
|[#255](https://github.com/zuizui0223/azami/pull/255)|50|2d440f44d20caa159cd871c31d64b23fa1fa9448|
|[#256](https://github.com/zuizui0223/azami/pull/256)|8|f53a3b30cf7757c26cd8cf81199b3656606094cc|
|[#257](https://github.com/zuizui0223/azami/pull/257)|15|fa6ed4db9fe5597406fc9bb74fc3d0b78c5721ed|
|[#258](https://github.com/zuizui0223/azami/pull/258)|4|d6b6415787c8fccac46df90709971cd9a525a13d|
|[#259](https://github.com/zuizui0223/azami/pull/259)|5|d2b3e9e46d70d627b611e4a865225fd3a7c61254|
|[#260](https://github.com/zuizui0223/azami/pull/260)|10|1411597635612f83ad6684e900fd56d12d478cd7|
|[#261](https://github.com/zuizui0223/azami/pull/261)|28|93fdbd7b87e14fd261d844e79d162014619a129a|
|[#262](https://github.com/zuizui0223/azami/pull/262)|4|31e8e886618c5720bc93f710a81e5ac0fa694ea8|
