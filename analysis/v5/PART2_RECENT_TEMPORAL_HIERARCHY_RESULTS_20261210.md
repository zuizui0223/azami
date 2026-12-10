# Recent spatial–seasonal–temporal hierarchy — verified results (2026-12-10 JST)

## Execution and aggregate audit
Fixed design 4f8ab514e731f85623b856312b6e6356baf6e182; implementation afd80b4e0c032337b5c4a3c11ee473517597c2c0; execution a72e3a69be8569b74ba61297fb58b8c1a621e20f. Run [48481902428](https://github.com/zuizui0223/azami/actions/runs/48481902428) both species SUCCESS, including synthetic and original-source gates. Actual ZIPs downloaded and independently inspected in the local container:
- CA 16371555655: SHA256 204c1e7724f5dffe7abf848714102ab8b78ffdfc622056973e85562c4310da5e.
- CV 16371031257: SHA256 d9c653b671f592951127b5ddcdb7ae15e56ae439d055c1d5a947e9a35f86bba2.
All eight ZIP members pass CRC. Read 240 effects, 24 mean shifts, four support rows and both receipts. Verified exact species/cohort counts, all support replay values, unique keys, omission counts, finite effect estimates, cross-half region+month+period identity (max error 2.23e-16), local MMD2 = 4 × period identity (max error 3.01e-16), fraction identity and half-mean identity. Fourteen signed component estimates with positive total are negative; retain them and leave fractions undefined when total is nonpositive. These are independent aggregate checks, not a second fit or independent biological replication.

## Fixed support and estimand
2018–2021 vs 2022–2025, same TDWG3 region and calendar month, symmetric nearest opposite-period raw coordinate support <=100 km, >=20 records and >=8 observers per period/half, opposite-half cross-period geographic support. 100865 observations on the exact strict roster. Equal region, equal supported month within region, equal period and globally disjoint observer-half masses. Observer-equal within each arm primary, record-equal sensitivity. Native common standardization, fixed Gaussian Fourier features h=.5. The signed cross-half product measures separation of empirical kernel means across strata, not total individual-level phenotypic variance, genetic variance, individual repeatability or an evolutionary rate. Half rosters share geography; observer disjointness is not ecological replication. Different numbers and extents of eligible regions/months prevent a direct causal native-versus-introduced or species contrast.
| Species/range | Early/late observations | Regions/shared 20-degree blocks | Region-month strata |
|---|---:|---:|---:|
| CA native |10450/20533|19/9|53|
| CA introduced |9848/17927|24/7|70|
| CV native |6214/11736|16/9|38|
| CV introduced |9761/14396|26/11|67|

## Primary joint phenotype hierarchy
Signed between-stratum feature dispersion, not TPD overlap, not the Part I individual-level covariance trace or PR218 climate trace. The component hierarchy is region -> calendar month within region -> period within region and month. Fraction uses positive total signed between-stratum dispersion; the estimated values can be negative. No clipping or renormalization to nonnegative fractions.
| Species/range/weight | Region | Month within region | Period within region-month | Total | Fractions (%) in that order |
|---|---:|---:|---:|---:|---|
| CA native observer |.00147387|.00055970|.00096069|.00299425|49.22 / 18.69 / 32.08|
| CA native record |.00144226|.00061036|.00033582|.00238844|60.38 / 25.55 / 14.06|
| CA introduced observer |.00070699|.00108555|.00027999|.00207253|34.11 / 52.38 / 13.51|
| CA introduced record |.00092304|.00101374|.00018562|.00212240|43.49 / 47.76 / 8.75|
| CV native observer |.00184944|.00149176|.00064846|.00398965|46.36 / 37.39 / 16.25|
| CV native record |.00228345|.00147206|.00027545|.00403097|56.65 / 36.52 / 6.83|
| CV introduced observer |.00206002|.00055453|-.00004310|.00257145|80.11 / 21.56 / -1.68|
| CV introduced record |.00185978|.00060205|.00011399|.00257582|72.20 / 23.37 / 4.43|

Region plus calendar-month terms account arithmetically for the majority in every joint phenotype specification (67.92–101.68%). This does not assert that every local distribution is stable or that the split-half period term is significantly different from zero. CA introduced has month > region in both point estimates; primary omission ranges for month [.00096897,.00114884] and region [.00060627,.00087273] do not overlap, but record omission ranges overlap. CV introduced regional component is larger than either term in both weights and remains so across the omission ranges. Native range period components exceed introduced period components in both species under both weights, but these are not a matched range-effect test. Differences in sampling support and precision remain. No sampling intervals or p-values were computed by design.

## Local versus pooled recent temporal discrepancy
| Species/range | Mean local signed MMD2 observer / record | Pooled signed MMD2 observer / record |
|---|---|---|
| CA native |.00384276/.00134328|-.00002625/-.00021275|
| CA introduced |.00111996/.00074248|.00040268/.00028588|
| CV native |.00259384/.00110180|.00038017/.00023849|
| CV introduced |-.00017240/.00045595|.00008443/.00006290|

CA native, CA introduced and CV native mean local period point estimates remain positive for every leave-one-region-out omission in both weights. CV introduced local period term changes sign between weights and omissions; no reproducible positive local difference. Pooled point estimates are generally small. The signed cross-half estimator need not obey the nonnegative true MMD or convexity inequality in finite samples. Do not truncate negative estimates, interpret absence of a positive estimate as equality, or claim local changes are biological from this statistic. No exact temporal individual panel.

## Signed mean trait shifts (late minus early, native SD units)
| Species/range | Angle observer/record | Chroma observer/record | Outline observer/record |
|---|---|---|---|
| CA native |-.017965/-.016462|+.006174/+.002860|+.007944/+.001703|
| CA introduced |-.009959/-.023776|+.034155/+.035848|-.004700/+.001171|
| CV native |+.059875/+.046308|-.045645/-.023744|+.005023/+.008165|
| CV introduced |+.019424/+.032071|-.025879/-.002650|+.053703/+.034340|

All absolute pooled mean differences <.06 native SD. CA introduced chroma, CV native angle, CV introduced angle and outline have positive signs in both globally disjoint observer halves under both weights and all region omissions. The largest observer-weighted mean shifts are CV native angle +.059875 and CV introduced outline +.053703; CA introduced chroma +.034155. Other signed directions may disagree between halves, weights or omissions. These fixed-endpoint descriptive results do not establish trends, selection, effects of introduction or developmental composition changes. Do not interpret a half-mean sign count as a significance test. All marginal endpoint estimates remain in the artifacts; CV introduced observer angle and outline have nonpositive total signed dispersion, so fractions unavailable.

## Fixed annual climate comparison
For the same roster and weights, the region term accounts arithmetically for 97.20–98.33% of the positive between-stratum annual-five climate feature dispersion. Observer primary CA native/introduced 98.33/97.22%, CV native/introduced 98.15/97.91%. These describe geographic composition under the SAME fixed annual climate normals; they do not compare actual weather or show temporal climate stability. Both CA introduced and CV introduced annual climate period terms positive in both weights, indicating the sampling distribution over fixed climatologies may differ between periods. Same region/month and <=100 km support do not guarantee climate balance. Climate and trait feature spaces have different dimensions/measurement, and their fractions are not causal partitions of a shared quantity.

## Interpretation and decision
The results give a bounded temporal layer to Part II: observed phenotype-distribution heterogeneity includes geographic and calendar-month components, with relatively smaller recent-period components under the tested ordering and supports. Temporal variation is not interchangeable with geographic variation; the balance depends on species, range and weighting. The annual normal result is a sampling-composition diagnostic; month effects may include flowering phenology, development, geography and observation process, not demonstrated seasonal plasticity. The recent data cannot reconstruct arrival-time evolution or infer centuries of conservation from contemporary photographs.

Retain as a separate descriptive time-scale sensitivity/context for the R3/R4 reporting lock, not an additional numbered main result, not a historical age analysis. FirstRecords v4.0 and frozen WCVP discrepancies remain a distinct long-term history gate. No first-record date assigned to a local record, no causal residence-age regression, no new time windows or outcome search. The next historical evidence priority is source- and geography-compatible regional first-record reconciliation, independently dated specimens or population genetic history; it is not another climate-to-mark model. Main, author-only manuscript, fixed figures and previously adopted R3/R4 estimands unchanged.
