# Climate-conditioned ordinal cross distance — verified empirical completion (2026-12-11 JST)

## Execution and audit
Fixed design687ec01d, core9348478d, implementation19c1fd77, workflow2d440f44. [Run48721690276](https://github.com/zuizui0223/azami/actions/runs/48721690276), job149769375557 SUCCESS. Numerical contracts, original authorized source restoration, immutable regional/whole-range/matching benchmarks, empirical calculation, private cleanup and inventory passed. Actual ZIP16490489551 SHA256 5778353efbf4df185ebff72e94aca5b946022d1b1334d2b025a6f541af666ee0, all nine CRCs pass. COMPLETE161089 observations,201 regions,402 regional rows/394 complete,1576 split rows,4 whole/16 whole-split rows,203 overlap replays,16 scope summaries,446 matched pairs and360 matched summaries. Independently reopened previous actual regional rank archive16490130116 SHA256 98b387377f4294ccf0513053c9dd0ad57fd54b8ceca3585fe6f2f7abc0103541, all seven CRCs pass. Local executed audit_ordinal.py SHA256 eaff68bd8162a2e0a42173b5a72169eed4d6b46edd96b890143b09eb921b1ad2. Replayed original region roster/counts, whole original climate and ESS20 support fields in workflow, regional overlaps, all split means, extrema and signs, exact squared distance identities, scope summaries and count correlations, all223 original assignments under two support rules, paired contrasts and omission extrema. Maximum independent serialized replay2.15383e-14; signed-distance identity error2.01228e-16. Runner overlap replay max2.13163e-14. Second local execution all four derived outputs byte-identical. depth_context.csv SHA256 cc390029180b4fc14d9b79130812a1515be6b0adab0f121577c88e409732e784; matched_support_decomposition.csv 35c73a8492f6f787d211e49e9dcdb0c60e44eef6a9c5ab21b03abe1df1f74faa; whole_verified.csv 4a7c4927c676abb678037b5a6adf1ee34fc5abec36e03d6acce1f8cc54d01c0b; audit_receipt.json e83ce0cce43fc343aec00fe47b395abff31095c90e9e6665a67f01f068346f11. This is an independent aggregate audit, not an independent raw fit or biological replication.

## Estimand and limitations
The new statistic compares four conditional ordinal moments, not the previous full copula TV. Three pair features equal Spearman rho/3 for continuous marginal laws; fourth is a centered third rank moment. Four disjoint-role partitions of original observations, with two four-role halves in each partition. Signed cross product estimates squared moment discrepancy under independent unbiased halves; ordinary mean squared difference equals cross product plus half squared disagreement. Under observation dependence, heterogeneous climate-weighted self-normalized records and support selection, unbiasedness is not guaranteed. Keep negative estimates. The statistic may miss changes in higher-order or nonlinear dependence. Do not convert this measure to TV, use negative values as negative population distances, or infer equality of copulas. Annual BIO15, equal record weighting, raw regional comparisons, original climate scale and kernel; no observer/month balancing or S1/external benchmark. Stable support requires original conditional ESS>=20 and each of eight roles in both arms ESS>=2 across all four partitions. Region eligibility inherited from PR234, not newly observer-free.

## Whole-range comparisons
Units are mean squared ordinal signature difference; multiply entries by 1e-4.

|Species|Support|Ordinary|Cross|Split disagreement|Positive cross partitions|
|---|---|---:|---:|---:|---:|
|CA|role supported|.77563|.43606|.33957|4/4|
|CA|stable|.76784|.43500|.33284|4/4|
|CV|role supported|1.15184|.20690|.94494|3/4|
|CV|stable|.91561|.18228|.73333|3/4|

Stable shared climate masses CA .690459316 / CV .657414286, retained .999954037/.999542730 of each original overlap. CA stable largest pair cross component angle/outline .000132397; CV chroma/angle .000052585, chroma/outline -.000011191, angle/outline .000014232, third .000017289. Four splits reused same underlying records; not independent tests, significance or a species interaction. Whole-range positive point estimates do not identify invasion-specific population dependence changes.

## Regional record-depth diagnostic
On identical stable support and same four features:

|Species/scope|Complete|Ordinary vs count rho|Cross vs count rho|Mean ordinary|Mean cross|
|---|---:|---:|---:|---:|---:|
|CA native LOO|37/40|-.949084|-.038883|.002271|.000428|
|CA introduced|48/50|-.876187|+.201270|.002614|.000107|
|CV native LOO|34/37|-.895782|+.175733|.002675|-.000062|
|CV introduced|74/74|-.857714|+.279063|.004504|-.000361|

Thus strong negative count association is markedly attenuated for the new metric; does not establish that all earlier full-distribution TV was artifact or that the remaining estimator is independent of sampling. On all-role support, correlations ordinary/cross CA native -.957643/-.367372, CA introduced -.877737/+.178208, CV native -.889982/+.540842, CV introduced -.792595/+.297767. Preserve this sensitivity. Stable support has eight explicit failures: CA introduced NCA/NEV; CA native BRY/TCS/TUR; CV native GRC/TCS/TUR. Retained mass can be small even among complete regions (minimum fraction .013827 CV introduced); report it, do not equate stable with complete climate adjustment. No formal p-values.

## Native geographic controls
Reused exact previous223 outcome-blind pairs without rematching. Count-and-overlap matched, mean introduced-minus-native cross signature distance, values in 1e-4 units:

|Species/scope|Role pairs|Role difference|Stable complete pairs|Stable difference|
|---|---:|---:|---:|---:|
|CA all introduced|21|-20.30820|19|-12.07904|
|CA North America|18|-20.60015|16|-11.10515|
|CA other|3|-18.55650|3|-17.27312|
|CV all introduced|25|+11.96212|23|+.48058|
|CV North America|22|+13.54645|20|+.79255|
|CV other|6|-.33225|6|-1.68349|

CV NA change .001354645 -> .000167929 on same20 retained pairs under role support -> .000079255 stable. Of total reduction, roster component -.001186715 (about93.0%) and within-pair slice support -.000088674 (about7.0%). Stable NA10/20 positive pairs; leave-one-pair range[-.000059807,.000123857]. Stable CV all introduced12/23 positive; omission extrema cross zero. CA all/NA negative averages across both matching rules/supports, with pair/roster heterogeneity, not evidence of biological constraint or evolutionary reduction. No robust excess in introduced CV, especially no defensible North American concentration of the low-order dependence signal. Preserve all 360 matched-summary rows.

## Additional synthetic validation under unequal climate weights
Executed validate_weighted_climate.py SHA256 4a16a3f1536259dac96f9f80d3d3244b8a438b9411017c322a910018f536f829 using unchanged tested ordinal core. 2 iid Gaussian dependence scenarios x4 depths x400 independent repetitions, unequal climate distributions N(0,1) vs N(.5,1.25^2), traits independent of climate by construction. At fixed climate coordinate0 use h=.5 truncated continuous Gaussian weights (not exact empirical deposition lattice), one random balanced partition; stable gate within this partition only. 16 support rows, CSV SHA256 aa80fcb4c2e50dea6ff3fab73a66ca76ab11423de2aa98da3388f7972e84c83a. All-role under identical copula, n32/64/128/512 ordinary means .08765308/.02592662/.00753315/.00110150, cross means -.00109674/-.00114536/-.00001854/-.00001036. Changed-copula truth .0070702422, cross means .01101804/.00747474/.00705713/.00719151. At n32 stable support 0/400 in both scenarios; n64 retained298/400 and306/400; at128 and512 all retained. Changed dependence n32 cross negative44.5% of single-partition estimates, MC SE of simulation mean .00275013. Thus strong finite-weight variation remains at low support even where mean inflation is reduced. Not an empirical calibration, four-partition support validation or proof under climate-dependent heterogeneous traits. No tuning by simulation outcomes. 

## Disposition
Fixed regional rank and ordinal comparisons complete. Strong existing evidence for broad observed phenotype-repertoire sharing, conditional climatic occupancy restructuring (especially BIO15 across geographic regions), and CV North American marginal chroma redistribution remains distinct from the modest whole-range dependence signal. Regional dependence comparisons are sensitive to original sample size and support; cross-feature estimator reduces the strong negative size association but gives no robust invasion-specific excess. Do not promote these results as pure three-way interaction change, adaptation, genetic ancestry, or causation. No new regression, SDM, rank-bandwidth, source-mixture or duplicate workflow search justified on the same cohort. Future biological identification needs genuinely independent/local comparable trait records, validated stage/colour measurements or source information. No Part I, main, manuscript or original estimator changes.