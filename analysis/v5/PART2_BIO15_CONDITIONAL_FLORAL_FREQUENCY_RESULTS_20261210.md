# Part II — common absolute BIO15 and floral frequency redistribution: verified completion

Fixed design 29b395dd, code380f2f95, workflow2e0f467f. [Run48578193216](https://github.com/zuizui0223/azami/actions/runs/48578193216), job149264313862 SUCCESS. Actual downloaded ZIP16422195244 SHA256 4ebadd672bce37951996c29155e0ca98f64dbc9baa27a9aca7f4dfd6575232b9 matches API, all seven CRCs pass; 161089 original observations,1296 climate-by-phenotype strata,3456 bounded transport rows,144 slopes,48 threshold rows,10 native scale,16 D1 replay. Original PR256 actual ZIP16418425188 SHA256 58be8e243b1f3bb63f4f3ce0ed47e3945ba7c00e0c12cdd6707296a87de28ed9, all six CRCs pass. Independently reran aggregate identities, all probability simplex and signed functional sums, support partitions, residuals, common-availability and original state marginals: max PR256 threshold error1.671e-14, phenotype masses4.874e-14, D1 numeric5.759e-16, actual probability/covariance identities9.77e-15. Unique keys and all transport numeric results finite. New retrospective three-stratum four-mixture diagnostic: 432 rows,108 endpoint sensitivity summaries, arithmetic errors <=3.34e-16, continuous full-frequency replay <=1.666e-15. Locally executed audit_pr258.py SHA256 e7e89a76fa4daf77a09090c568ff31ccdab0a28ca144d97aafa92476c21bc055; audit ZIP SHA256 858ec33c3e8a75151a82887ef5d3e459caec35454e70fbd58b5ff6fd8d542d1a (five members CRC pass) supplied separately. No independent biological replication, raw refit in the aggregate audit, or change to frozen estimators.

## 1. Direct BIO15 conditional-frequency transport

The fixed contemporary native reference frequency h_N(e) of each event is evaluated on the target smoothed BIO15 marginal (h=.5, step=.25). Missing-density support bounds allow any probability on unrepresented mass, not uncertainty in estimated h_N. Availability mass from original PC3 background, both record/observer weights, two backgrounds. Not the Part I multivariate partial regression or ancestral reaction norm.

Primary 200km record, common availability, probabilities:
|Species|Native observed high chroma|Introduced observed|Native-frequency transport interval|Residual interval|Omit CAL actual|Omit CAL transport interval|
|---|---:|---:|---|---|---:|---|
|CA|.197693|.214293|[.199338,.199365]|[.014928,.014954]|.214334|[.199219,.199246]|
|CV|.197865|.269059|[.185164,.185288]|[.083771,.083895]|.274094|[.201316,.201421]|

All four adjusted settings, high-chroma residual bounds entirely positive for both species, CA +.009769–.014954, CV +.078850–.085928 (minimum lower to maximum upper). CAL deletion at fixed original weights CA +.009752–.015115, CV +.063217–.072778. Raw also positive: CA +.003374–.010217, CV +.079201–.081859; omit CAL raw +.003327–.010233 /+.064455–.066080. These are arithmetic ranges across specifications, not CIs. CA native observer split high-chroma residual +.002756–.009014, CV -.004513 to-.000917. Split is repeatability context, not a geographic matched null or significance test. All original endpoints retained: CA adjusted full/omit CAL negative low-angle/high-outline/middle-chroma, positive high-angle/middle-angle/low-outline/middle-outline/high-chroma in all four; low-chroma mixed. CV full positive high-angle/high-chroma/low-outline, negative low/middle chroma/middle-outline; low-angle and high-outline mixed, middle-angle negative3/4. After CAL omission CV low-chroma mixed and low-angle/high-outline positive all4, high-angle/high-chroma/low-outline positive and middle-angle/middle-chroma/middle-outline negative all4. No promotion of retrospectively favorable endpoints. Numerical-positive support sensitivity retained in the original tables.

Primary CV high-chroma signed residual contribution shared mass +.039098–.039114, excess mass +.044673–.044781, sum +.083771–.083895. After CAL omission shared +.041313–.041324, excess +.031360–.031454. Not restricted to excess climatic mass. Do not infer the new excess component is historical climate novelty. The represented full mass in primary CV .999876; nearly complete numerical support does not demonstrate precision of the native conditional curve.

## 2. Same absolute climate thresholds for every phenotype

Primary common availability,200km record: unconditional native BIO15 q05/q95, no phenotype-specific climate cutoffs. High-chroma frequencies by recorded BIO15 climate stratum:
|Species|Climate stratum|Native|Introduced|Omit CAL introduced|
|---|---|---:|---:|---:|
|CA|low|.200787|.196375|.196375|
|CA|middle|.198705|.213517|.213419|
|CA|high|.176410|.226468|.227088|
|CV|low|.226720|.300137|.300137|
|CV|middle|.197616|.270859|.271035|
|CV|high|.173933|.220849|.205500|

CV high-chroma increase in all three strata, all four adjusted settings, both full and CAL-deleted; difference ranges full low +6.028–7.342pp, middle +6.382–7.324pp, high +4.692–6.972pp. Omit CAL high +3.157–5.753pp, other strata positive. CA high-chroma low stratum negative all4, middle and high positive. CV low-chroma frequency increases within both climate tails but decreases within middle climate stratum in all four settings, despite lower overall frequency. This apparent contrast reflects changed climate mass and conditional composition; retain instead of claiming all low-chroma groups decline. Coarse strata are not exact continuous climate matching; within-stratum climate composition can still differ.

## 3. Retrospective exact four-mixture arithmetic on three fixed climate strata

For climate stratum c, p_r(c) observed mass, h_r(t|c) observed trait frequency. Q_ab=sum p_a(c)h_b(t|c); NN/II original marginal event frequencies; IN changes climate composition only; NI changes conditional frequencies only. Symmetric composition C=.5[(IN−NN)+(II−NI)], K=.5[(NI−NN)+(II−IN)]; C+K=II−NN exactly. This is a different coarse-stratum estimand from continuous transport, not a second confirmation of causal effect.

|Species/event, primary 200km record adjusted|NN|IN|NI|II|C (pp)|K (pp)|
|---|---:|---:|---:|---:|---:|---:|
|CA high chroma|.197693|.193038|.213332|.214293|-.1847|1.8447|
|CV low chroma|.184377|.162323|.160166|.161059|-1.0580|-1.2738|
|CV middle chroma|.617758|.635661|.570017|.569882|.8884|-5.6761|
|CV high chroma|.197865|.202015|.269817|.269059|.1696|6.9498|
|CV high chroma omit CAL|.197865|.206054|.269219|.274094|.6532|6.9697|

All four CV adjusted full high-chroma symmetric climate-composition terms -.5244 to+.1696pp versus conditional difference +6.4053–6.9498pp; omit CAL +.3579–.6532pp composition, +6.2709–6.9697pp conditional. Low chroma has negative composition and conditional terms in full four settings, conditional sign mixed after omission. CA high conditional +1.0970–1.8447pp, composition -.1847 to+.1315pp. Continuous BIO15 transport and three-stratum swap differ in within-bin representation and symmetry; compare directions, not their numerical values as identical estimates.

## 4. Relation to Part I and claim boundary

Direct recorded marginal chroma-on-BIO15 slope in adjusted native CA -.029484 to-.021834 and introduced +.011806–+.013215; CV native -.043326 to-.038926 and introduced -.035893 to-.027974 (CAL deletion introduced -.058354 to-.053215). Native standardized coordinates, one-predictor marginal descriptive slope, not R2's regional multivariate partial coefficient +.206/+ .226. Different weighting, aggregation, taxa and conditioning. Thus no contradiction or evidence of a causal reversal from the earlier Part I result. CV common BIO15 mass about .542–.563; even on this shared mass mean chroma is higher in introduced (difference approximately .125–.161 native trait SD, all four adjusted full settings). Do not infer source-specific response or selection.

The observed broader occupied BIO15 distribution cannot by itself reproduce the high-chroma frequency of either species under this fixed contemporary native marginal response, especially CV. PR256 showed the converse: changing measured phenotype frequencies alone cannot reproduce BIO15 breadth. Together these are descriptive non-equivalence of distributional changes, not biological independence, physiological tolerance, ancestral state or a proven common mechanism across Parts I and II. Other climate covariates, geography, source histories, observation bias and unmeasured traits remain alternatives. PR249 source outer bounds unresolved; PR257 CA angle measurement composition is a separate diagnostic. No new model search, uncertainty test, Part I, main, manuscript or original-estimator edit.

## Disposition
Completed the previously frozen direct connection test and all-endpoint aggregate audit. No new raw run needed to obtain these results. A causal explanation would require independently informative source/trait/fitness or environmental evidence, not tuning another marginal slope to the same outcome. The distinct five-dimensional availability question remains separate from current PC3-derived weights. 
