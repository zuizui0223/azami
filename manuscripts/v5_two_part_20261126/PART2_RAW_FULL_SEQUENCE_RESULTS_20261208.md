# Part II — full raw observation geometry → redistribution: verified results (2026-12-08)

## Execution and independent aggregate verification
[Run 47861331062](https://github.com/zuizui0223/azami/actions/runs/47861331062) success; source 207a15070f2307dfa0ea494623bc92757c75a597; artifact 16076654347 (408163 bytes), downloaded SHA256 6d5418c2c3d178f41b018b6251fbe401c8173a7cfb632120ccab35e6f6eb9ba4 equals GitHub digest; ZIP CRC passed. Independently checked with a separate local Python aggregate audit (not a source-record refit): 14 CSVs and receipt; geometry set/ratio identities, all 12 interval endpoints from 796 (4×199) bootstrap rows, classification/membership/local profile destination and hemisphere count partitions, original cohort counts, Holm calculations, t/F P values and interval arithmetic, all 7272 conditional curve points, joint-gain identity, and shared-climate counts pass. Geometry rows 24, MC half rows 16, classification rows 198, membership 396, rarity 6, trait tests 72, coefficients 144, local profiles 528, gains 192, shared climate 24. Maximum importance-mass discrepancy from 1 across full geometry rows .006187; all volume ESS >=100, all original intervals valid. Primary climate volume estimates vary more between MC halves than primary trait sharing; report those diagnostics. Full analytical validation in PART2_RAW_FULL_SEQUENCE_DESIGN_20261208.md. No record-level data downloaded; aggregate consistency is not independent ecological replication.

CA 45875 native/40577 introduced and CV 30560/44077 = 161089 complete original observation records; no geographic averaging or observer-cell thinning in primary distributions. Original balanced climate boundary is only a sensitivity/reference replay. Primary availability-corrected PCA-env uses all climate-complete original occurrence records (297622, not restricted by trait eligibility). Climate_pca old-reference row counts label this full source universe, not the old balanced reference fit size. Separate 5D Gaussian climatic geometry uses joint trait-eligible observations for consistency with trait comparisons. Full Gaussian mixture, h=.5 in raw-native standardized units, 95% density content, two-component importance proposal 16000 points/group; shared-block resamples with fixed proposal and scale, 199 valid draws per primary endpoint. Numerical estimator, scale, climate membership, and sampling distribution differ from old cell/R method: no attribution of result change exclusively to cell averaging.

## R3A — climate occupancy and geometric extent
| Species | Old/new PCA-env Schoener D | Old/new introduced density mass outside native core | New 5D climate volume ratio [97.5% interval] | Fraction of introduced volume shared with native [97.5% interval] |
|---|---|---|---|---|
| CA | .473938/.528807 | .188451/.302169 | 1.308389 [.401067,3.274582] | .239311 [.054374,.400306] |
| CV | .442454/.572085 | .439794/.305459 | 2.435618 [.804461,4.634269] | .166692 [.042509,.308920] |

Both raw climate-volume intervals include 1 (old CV volume-expansion interval excluded 1); do not retain a confirmed total climate-volume expansion claim. Extensive occupancy outside native reference is distinct from a larger total volume. PCA-env density mass, volume fraction, and raw record fraction are different quantities. Density-adjusted climate volume ratios .872816/1.883617, shared fractions .404999/.284349. Primary 5D MC-half ratios CA 1.288513/1.324885, CV 2.527019/2.344904. Raw core95 classification: CA 30390 analogous/10182 novel/5 outside PCA grid; CV 30540/13536/1. Old fixed boundary: 404/4956 novel records. Raw alternative density-surplus 29989/34451 records, different estimand.

## R3B — trait geometry
| Species | Primary native/novel records | Raw trait volume ratio [97.5% interval] | Shared fraction [97.5% interval] | Jaccard [97.5% interval] |
|---|---|---|---|---|
| CA | 45875/10182 | .878356 [.747991,1.037707] | 1.000000 [.909554,1] | .878356 [.733663,.918997] |
| CV | 30560/13536 | .945972 [.874929,1.010629] | .985718 [.936861,.996190] | .920031 [.844010,.944057] |

Both lower bounds exceed .5. No supported larger total trait volume. Observer-balanced/density-adjusted shares CA .999209/.994226, CV .992501/.936936. Keeping old core95 boundary (different, much smaller novel group): record-weighted share CA .948518, CV .981639; density-weighted .915307/.884445. All majority sharing. Primary MC-half shares CA 1/1, CV .985475/.984394. Native vs analogous geometry also strongly overlaps (raw shares 1/.928558); do not infer greater convergence in novel climate from comparing these point estimates without a direct test. Old cell native-novel sharing .983080/.815296; new result supports majority sharing, not exact complete containment or genetic standing variation.

## R3C — direct observation membership and rarity
Primary raw-core95 novel records within native 3D HDR: CA 9987/10182 = .98084856; CV 13282/13536 = .98123522. Outside-HDR 195/254, despite near-total estimated volume sharing. Old-boundary novel within raw trait HDR 394/404 and 4864/4956. Native raw 5D Gaussian climate-exterior records within trait HDR 21932/22377 and 26300/26867. These are descriptive fractions, not independent binomial trials. No observer/density-adjusted membership boundary in this implementation.

| Region | CA familiar/total novel | CV familiar/total novel |
|---|---:|---:|
| North | 9657/9843 | 10916/11137 |
| South | 330/339 | 2366/2399 |
| Australia window | 87/88 | 192/196 |
| NZ window | 243/251 | 3/3 |
| Southern South America | 0/0 (unavailable) | 1158/1173 |
| Southern Africa | 0/0 (unavailable) | 1011/1025 |
Regional counts are geographic windows, not independent introductions or genetic lineages; no regional hypervolume inference. South CA sample sparse; no direct north-south difference test. Within raw-core95 novel climate, outside-vs-inside HDR profile CA chroma 38.548 vs 20.297, angle 92.628 vs 75.882, outline 1.3501 vs 1.0181; CV 45.483 vs 30.753, angle 90.285 vs 67.340, outline 1.2955 vs 1.0127. Circularity of using trait-defined boundary to describe distinguishing traits; not independent evidence of selection or a climate mechanism.

Raw native KDE density-rarity, standardized within-destination rank association: CA -.031065 (95% pointwise -.049612,-.012518, Holm2=.00294289); CV -.054797 (-.070779,-.038814, Holm2=2.072873e-7). Observer/density weighting -.015201/-.039389 CA, -.052668/-.031905 CV. Both negative and small, unlike old cell heldout-reference positive .061582/.151288. New method uses full native reference, different estimand (not held-out), and observer/block two-way cluster approximate inference. No causal interpretation; rare climate does not imply rare trait in this specification.

## R4 — raw local phenotype representation
Local raw-core95 cohorts within 100 km opposite-class support, destination × spatial stratum FE; CA 6689/6547 (13236, 11 blocks), CV 9705/7184 (16889, 19 blocks). All three linear/quadratic terms together. All 12 trait-block slots retained, 9 estimated, none Holm-supported; CA alternative covariance insufficient. Core95 Holm12 CA chroma .162042, angle 1, outline 1; CV chroma .155745, angle .081405, outline 1. Alternative CV trait blocks all unsupported. No robust trait-specific omnibus localization. All 24 coefficient slots retained, 18 estimated, one Holm-supported: CV core95 angle quadratic -.047184 (P=.001820, Holm24=.043674); observer/density slopes -.051477/-.051937; native-HDR subset -.047851 (descriptive, weights -.053631/-.046516). Alternative definition +.009780 (Holm24=1); hence definition-sensitive, not robust or confirmatory. CV chroma b=.131579 (Holm24=.841966), c=-.058268 (.101828); original cell-based curvature support does not reproduce. Raw-core95 CA chroma b=-.139733 (Holm24=.322351); no supported directional tilt. Do not equate separate coefficient-family finding with joint trait-family support.

Pooled local unadjusted low-chroma fractions (not conditional regression coefficients):
| Species | All local raw | Inside native HDR raw | Observer-balanced all local | Density-balanced all local |
|---|---|---|---|---|
| CA | 16.968→21.369% | 17.046→21.520% | 17.894→17.912% | 18.648→16.539% |
| CV | 17.486→16.509% | 17.466→16.579% | 16.911→15.842% | 16.943→12.560% |
Native HDR local counts CA 6541/6408, CV 9464/7057. CV raw high tail 25.059→23.274%, not universal enrichment; alternative density-surplus low tail 14.889→16.966% under raw record weighting. CA raw core95 low tail increases, direction sensitive to weighting. Compare with old low-tail contrasts only as distinct estimands, not refutation by one-factor aggregation experiment.

Primary raw core95 joint-quintile total positive gain CA .093295, CV .081299; share of gain in native-observed bins .999965/1.0. Inside-HDR gains .094671/.080364, share 1/.998237. Alternative/weight variants similarly almost all within native bins. Native bin occupancy is broad; outside-bin support definition and large reference sample size make this largely expected. No null of preferential gain; not proof of selection, genetic standing variation or a significant overall distribution shift. This is descriptive empirical positive-mass redistribution, separate from smoothed HDR geometry.

## Integration decision
The strongest Part II observation is extensive native phenotype repertoire sharing during climatic occupation outside native reference, consistently across both species and raw weighting alternatives. Neither total climate-volume expansion nor a general specific phenotype frequency shift is robustly supported in the new primary sequence. Most observed positive frequency gains occur within familiar bins, but no preferential-use test is supported or implied. Main story: climatic and floral phenotypic novelty can be decoupled. No claim of accelerated evolution, selection from standing genetic variation, convergent evolution or hemispheric cause. Keep old cell analyses, old rarity and coefficient results as separate sensitivity/estimands, not cherry-picked confirmation. No manuscript/poster/main edits. Prior geographic-distance analysis remains secondary. No additional model family started. Use raw whole sequence as active Part II evidence as requested.
