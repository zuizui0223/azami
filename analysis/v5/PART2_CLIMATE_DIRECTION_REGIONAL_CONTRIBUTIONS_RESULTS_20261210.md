# Directional BIO15/RSDS distributions and physical-axis phenotype composition — verified completion (2026-12-10 JST)

## Execution and audit
PR256 fixed design1724b6c3, code b1b40822, workflow001b71a8. Run [48571098342](https://github.com/zuizui0223/azami/actions/runs/48571098342) SUCCESS; actual downloaded ZIP16418425188 SHA256 58be8e243b1f3bb63f4f3ce0ed47e3945ba7c00e0c12cdd6707296a87de28ed9 matches API, all six CRCs pass. Original161089 observations,1984 direction/13280 regional/992 mass/10 native scale/16 D1 rows. Original PR255 actual ZIP16408327628 SHA256 4aa3992e0f36a28879fa396840e7980b967a8278f17ff5734e1deee15a802c5c, seven CRCs pass. Independently checked unique keys, finite results, all signed delta/side/variance identities, state-specific fixed-center moments, quantile order and spans, all state-weighted common/symmetric summary values,7936 original BIO15/RSDS geographic covariance diagonal rows,992 masses,10 scales,16 D1 replays and every additive regional sum. Maximum errors: PR255 covariance3.4284e-12, mass7.2209e-13, scale0, D1 5.5511e-16, state-weighted summaries1.1546e-14, regional sums5.3291e-15. Local audit initially used direction.csv normalized conditional mass instead of actual state probabilities in masses.csv, caught by mass-sum assertion; corrected that audit and reran all checks. No change to original computation, empirical estimator or input. Aggregate-only verification, not independent raw-data fit.

## 1. Two-sided, asymmetric BIO15 dispersion in both species
Original recorded standardized climate coordinates, unchanged PC3-derived common availability, common weights over 27 fixed native-defined joint phenotype states. Each reported quantile is the common-weighted mean of state-specific inverse empirical-CDF quantiles, not a quantile of the pooled marginal. Signed introduced minus contemporary native differences:

|Species / background / weight|Mean|Record q05|Record median|Record q95|Low-tail mass difference (pp)|High-tail mass difference (pp)|
|---|---:|---:|---:|---:|---:|---:|
|CA 200km record|.164417|-.171450|-.520535|1.548600|11.1440|21.9934|
|CA 200km observer|.239569|-.147205|-.449673|1.640209|9.0805|22.7766|
|CA full record|.114968|-.189653|-.534430|1.505338|12.4230|21.4423|
|CA full observer|.173351|-.164220|-.486096|1.542250|10.1873|21.5524|
|CV 200km record|.269687|-.532992|-.728663|3.262756|28.7779|19.3721|
|CV 200km observer|.256344|-.489465|-.743700|3.297694|27.3933|18.3898|
|CV full record|.438616|-.518184|-.662573|3.412294|27.4646|21.9711|
|CV full observer|.424070|-.479880|-.693411|3.442158|26.1816|20.8104|

Strict tails below/above the state-specific contemporary native-reference q05/q95. Both species 108/108 state-by-adjusted-setting comparisons: q05 lower, median lower, q95 higher; both record tail masses greater; regional-centroid q05 lower/q95 higher and both centroid tail masses greater; both low and high contributions to the within-TDWG1 among-TDWG3 variance greater. Means positive in most, NOT every state (CA21–25/27, CV23–25/27 by setting). Native unweighted BIO15 SD CA12.064950/CV10.848713 in original source units. Raw two-weight mean/q05/q95 contrasts also show two-sided broadening, but CV raw median rises (.279409/.387316 native SD, record/observer), unlike all adjusted medians. CA raw low-tail probability increases in25–26/27 states, q05 negative in25–26/27. No claim that every raw state changes identically. Native observer splits show mixed signs, not geography-matched independent nulls. No formal significance/equivalence/causal inference.

At primary 200km record, common-state strict tail probabilities CA lower .048486→.159926 and upper .048833→.268766; CV lower .049029→.336808 and upper .048196→.241918. The lower tail of CV carries more mass than the upper, yet the increase in squared distance around a fixed native center is more pronounced on the high side (CV low+.903986 to+1.021459, high+3.947290 to+4.902044; CA low+.369153 to+.495574, high+1.276891 to+1.558596). These squared distances include mean displacement and are not variance about each arm's own mean.

Within-TDWG1 among-TDWG3 variance has positive increments on both sides of each arm's own TDWG1 centroid: CA low+.783623 to+.804391/high+1.042881 to+1.113394; CV low+1.403285 to+1.765524/high+3.189348 to+3.637036. This is geographic decomposition, distinct from native-reference climate tail probabilities. No claim about drought, actual flowering-period rain, individual tolerance or historical expansion.

## 2. Geographic concentration, not uniform global replication
Retrospective arithmetic on all exported groups, with original state weights and original parent centroids fixed. No geographic exclusion or re-estimation. In common-phenotype adjusted target distribution, North American observed probability mass CA96.8–97.4%, CV90.6–93.0%; its share of the introduced intermediate-geography BIO15 variance component CA99.88–99.91%, CV97.05–97.50%. Thus the whole-range contrast is largely North American, not equally replicated across continents.

CV California has 11.9–15.4% of standardized target mass, 56.55–58.98% of target intermediate-geography BIO15 variance, and 51.10–57.13% of target high-tail mass. Largest CA exported TDWG3 contribution (Oregon or Ontario) is only13.98–16.40%. The lower side of CV receives substantial contributions from Ontario, Massachusetts and New York. Primary CV California contribution3.104311 out of target5.418962; Ontario .450920. These are nonnegative additive terms, NOT estimates of what would happen after removing a region. No full leave-California-out analysis; dropping its contribution with fixed centroids and weights cannot serve as one. Sparse published groups already pooled by original support rule, no small group disclosure. Cross-species values use separate native scales; no formal species interaction.

## 3. New aggregate physical-axis frequency-swap calculation
A retrospective extension of PR250's four-mixture arithmetic, without any new fit. Actual joint phenotype weights p_r and state conditional means u_r and variances v_r from PR256. For Q_ab use p_a and moments from b:
mean = sum p_a u_b;
variance = sum p_a [v_b+(u_b-mean)^2].
NN and II reproduce unconditional recorded-coordinate moments, not the common-state weighted mean of conditional variances. IN changes only weights, NI only the conditionals. Symmetric composition term = .5[(IN−NN)+(II−NI)]; conditional term = .5[(NI−NN)+(II−IN)]. Recomputed all original32 conditions, both BIO15 and RSDS, both means and variances (128 rows), exact marginal replay max5.7732e-13, signed decomposition identity2.2205e-16. These are mathematical mixtures and signed components, not causal attributions or historical states.

|Species / adjusted setting|NN variance|IN variance|NI variance|II variance|Composition|Conditional|
|---|---:|---:|---:|---:|---:|---:|
|CA 200km record|.904694|.907467|2.748149|2.756266|.005445|1.846127|
|CA 200km observer|.917235|.920532|2.777192|2.786211|.006158|1.862818|
|CA full record|.971260|.973842|2.720215|2.726600|.004484|1.750856|
|CA full observer|1.024398|1.026257|2.728849|2.736679|.004844|1.707437|
|CV 200km record|1.237092|1.226315|6.251551|6.205536|-.028396|4.996840|
|CV 200km observer|1.234181|1.216237|6.097082|6.042381|-.036323|4.844522|
|CV full record|1.206350|1.197139|6.894892|6.849571|-.027266|5.670486|
|CV full observer|1.202029|1.186904|6.750818|6.694908|-.035518|5.528396|

Across all four settings the absolute composition component is .2554–.3295% CA and .4832–.7554% CV of the positive net BIO15 variance change. The CV component is negative in every setting, CA small positive. Thus replacing only the probabilities of the measured floral states while keeping the corresponding native climate distribution moments does not reproduce the wider occupied BIO15 distribution. This extends the result to the original physical axis, not a new causal effect or proof that all finer genetic or functional states are equivalent.

## 4. Connection to chroma and Part I, without conflating conditioning direction
Marginalized the same fixed joint categories over actual angle/outline weights within each chroma group; all 192 state-marginal rows (both variables,32 conditions,3 groups). At 200km record, common availability:
|Species/chroma|Native/introduced phenotype mass|Mean BIO15 difference|BIO15 variance difference|
|---|---|---:|---:|
|CA low|.193626/.181785|.051194|1.833893|
|CA middle|.608681/.603922|.159172|1.849580|
|CA high|.197693/.214293|.285214|1.870146|
|CV low|.184377/.161059|.278998|4.997757|
|CV middle|.617758/.569882|.345184|5.129432|
|CV high|.197865/.269059|.042504|4.534524|

All three chroma groups broaden in BIO15 variance under every adjusted setting. CA high group mean difference .230337–.354464 vs low .011595–.119213; CV high group .040190–.180175 vs low .278998–.518517 and middle .311055–.532138. These inverse conditional climate means E[BIO15|chroma group] are NOT the Part I adjusted coefficient of chroma on BIO15, nor an assessment of fitness. The wider climate distribution is not restricted to the increased high-chroma group.

Reopened [Part I R2 frozen integrated record](https://github.com/zuizui0223/azami/blob/1d033be6433087f351a61abba470b4ad5b42d1cb/manuscripts/v5_two_part_20261126/V143_PART1_INTEGRATED_TEXT_20261209.md): chroma–BIO15 regional partial coefficients +.206 (1°)/+.226 (5°), conditional pointwise intervals positive, none of original30 tests pass Holm. Different taxon coverage/scales/estimand. Reopened [prior PR184 signed local direction audit in JTNM](https://github.com/zuizui0223/azami/blob/289c304ede22bc3b83b4f7532271fddc28f5444b/docs/JTNM_PART2_BIO15_RESIDUAL_RESULTS_20261210.md): CV low chroma lower in all five old direction groups, including group with negative mean BIO15 difference; high-tail signs mixed. That historical local comparison and annual climate distribution here are not identical estimands. Do not claim an established common mechanism across Parts I and II. The new results show why the existence of a positive climate–trait association alone does not make phenotype-frequency change sufficient for explaining the altered occupied climate breadth. Distinguish annual precipitation seasonality from precipitation amount, drought, or photographed-month anomaly.

## Disposition
The directional question is answered descriptively with actual empirical outputs. The shared observed floral repertoire occupies a broader, asymmetrically redistributed seasonality distribution in both species, especially through finer geographical region differentiation, not primarily through swapping observed phenotype frequencies. CV upper-side dispersion is geographically concentrated; no statement of universal independent introductions. Partial original PC3-derived common availability remains, no 5D availability matching, no chronological measurements, true source probabilities, heritability or fitness. R3, R4, prior positive and negative results retained, no new raw fit, model search, confidence intervals, original estimator, Part I, manuscript, figures or main change. Additional audit script and all aggregate arithmetic outputs supplied separately for reproduction. 
