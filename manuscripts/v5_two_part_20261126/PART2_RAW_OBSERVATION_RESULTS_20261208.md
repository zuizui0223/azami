# Part II — original-observation results (2026-12-08)

## Execution and scope
Run [47857744530](https://github.com/zuizui0223/azami/actions/runs/47857744530) completed successfully; source c4f23bf855a486bc53ea22eb9c5d1cd020a574f6; artifact 16076792029, 24559 bytes, SHA256 2f6711b08104d63dd32aed5e45dbe30342af32af164fc3a47a2f59b1d5f87d6a matches downloaded ZIP and CRC passed. Independent aggregate checks: all 7 files, 4 cohort, 6 native reference, 198 regional, 96 distance, 22 local support, 132 local fit rows; source count, regional/hemisphere/pooled partitions, tail mass and fixed-family Holm, t P and pointwise interval calculations match. Distance 32 planned slots (24 estimated, 2 Holm-supported); local chroma 12 slots (4 estimated, 2 Holm-supported). Aggregate-only verification, not an independent record-level replication.

No geographic-cell aggregation, no observer-cell thinning for phenotype inference. One original observation-level trait median per obs_id, not independent individuals/genotypes; the original balanced climate sample is used *only* to replay the fixed climate PCA/HDR boundary (Schoener D .473938 CA, .442454 CV). Classify each original observation individually. Primary raw record weighting; 20-degree spatial blocks and observers provide approximate two-way clustered covariance. Raw nearest native observation (great-circle km) and nearest standardized five-axis climate distance; phenotype reference mean of 20 closest native observations in climate space. This reference, scaling, cohort, weights and local-comparison design differ from prior cell models, so comparison is not a one-factor experiment isolating the causal effect of aggregation.

| Species | Source native | Source introduced | Eligible native | Eligible introduced | Native / introduced observers |
|---|---:|---:|---:|---:|---:|
| CA | 78646 | 70964 | 45875 | 40577 | 18229 / 21929 |
| CV | 62368 | 85644 | 30560 | 44077 | 13362 / 25754 |
Total source 297622; eligible 161089. CV raw native chroma q20/q80=16.309893/41.761227; CA=13.601471/26.907248. Thresholds differ from cell-equal native quantiles.

## Distance associations — separate from local climate-class contrasts
Standardized within-destination log geographic and climate predictors, response in native observation trait SD units; original joint RMS is nonnegative, a smaller value means less deviation from the climate-neighbor reference, not evolutionary convergence.

| Species/scope | Records/blocks/destinations | Joint RMS geo beta [95% pointwise] | Climate beta [95% pointwise] | Geo Holm32 |
|---|---|---|---|---|
| CA all | 39638/15/4 | +.001754 [-.008403,.011910] | -.012463 [-.026802,.001876] | 1 |
| CA south | 21/2/1 retained, insufficient | NA | NA | NA |
| CV all | 44066/30/6 | -.026679 [-.032956,-.020402] | +.000335 [-.007149,.007819] | 4.585716e-8 |
| CV south | 7238/10/3 | +.000658 [-.012125,.013441] | -.002921 [-.016750,.010909] | 1 |

CV all joint RMS raw/observer-equal/density-adjusted geo coefficients -.026679/-.026173/-.018951. CV south +.000658/+.007543/-.019279, inconsistent. CV all signed chroma geo beta -.062831 [-.094638,-.031024], Holm32=.01112242; observer/density sensitivity -.071103/-.008782 (strong attenuation). Other 30 planned slots not supported. This means a small negative pooled within-destination association in CV, not a positive effect of movement, not genetic origin, and not a significant hemisphere difference. Earlier south cell negative -.102237 (Holm .047667; small-cluster sensitivity unsupported) is not reproduced here. Do not give southern convergence headline; CA south lacks support despite 960 raw eligible southern introduced observations (838 analogous/117 novel/5 outside reference grid). No direct north-south slope contrast; all-range and south estimates use different scaling. No climate distance support for any of 32 slots; cannot infer no environmental effect, especially because phenotype reference is constructed from climate.

## Regional phenotype frequencies (raw record unadjusted)
CV observed analogous -> novel; native lower/upper fifth cutoffs.

| Destination | Observations | Low chroma % | High chroma % | Chroma mean C* | Joint RMS |
|---|---:|---:|---:|---:|---:|
| Central North America proxy | 4717/242 | 14.90→16.12 | 29.32→27.27 | 33.33→32.55 | .966→.954 |
| Other North America | 28391/3318 | 16.26→14.47 | 27.41→23.81 | 32.63→31.65 | .957→.906 |
| Australia window | 3767/62 | 15.69→6.45 | 17.12→19.35 | 29.47→31.31 | .872→.831 |
| Southern South America | 355/1000 | 20.85→19.80 | 18.31→22.00 | 29.14→29.81 | .904→.919 |
| Southern Africa | 1793/261 | 13.33→18.77 | 19.85→13.41 | 30.81→27.60 | .879→.932 |
| South hemisphere | 5921/1328 | 15.27→18.90 | 18.00→20.18 | 29.86→29.44 | .876→.917 |
| North hemisphere | 33199/3628 | 16.07→14.61 | 27.66→23.79 | 32.72→31.63 | .958→.908 |

One northern CV introduced record outside PCA grid; excluded from climate-class contrasts, retained in distance analysis if region supported. CV southern pooled direction differs from local contrasts and density reweighting: observer low tail 16.28→17.53%; density low tail 16.56→14.53%. Strong heterogeneous observation density/region composition. Australia low tail declines under all three weighting modes; high tail changes direction with weighting. South America low tail essentially unchanged unweighted, density-adjusted 9.82→21.06%; Africa low tail increase under raw and observer weights, density 14.01→14.04%. Do not pool southern regions as independent invasion lineages. No regional tests of differences and no p-value for descriptive raw frequencies. CA NZ raw 688/108, low chroma 20.64→12.96%; its geographic block support remains sparse. CV Australia raw high tail is not evidence of universal high-chroma concentration; the prior cell-based all-cell and matched estimands differ.

## Local raw climate comparison
Nearest opposite climate class within 100 km and same destination, both classes within destination×20-degree spatial stratum. No one-to-one matching. Stratum FE linear probability differences (percentage points), no geographic aggregation. Distinguish local support count from number of independent blocks. CV all 13565/4647 records (18212 total; 19 blocks, 11208 observers), north 12674/3400 (16074; 12 blocks), south 891/1247 (2138; 8 blocks). Southern CA local model support gate fails. Four of 12 slots estimated, only two supported; nested global/north analyses are not independent evidence.

| CV scope | Tail | Raw record difference pp | Observer-balanced pp | Density-balanced pp | Holm12 |
|---|---|---:|---:|---:|---:|
| All | low | -2.805 | -3.008 | -.380 | .011424 |
| North | low | -3.114 | -3.022 | -.525 | .006642 |
| South | low | -1.112 | -3.124 | +1.068 | NA (8 blocks) |
| All | high | +1.029 | +.970 | -.928 | 1 |
| North | high | +1.515 | +.811 | +.596 | .886600 |
| South | high | -1.638 | +1.948 | -16.869 | NA |

All low raw pointwise 95% CI -4.314 to -1.296 pp; north -4.542 to -1.686 pp. Density weighting greatly attenuates the low-tail contrast (not a significance test for weighted estimates). Thus low chroma depletion is supported for the primary record-weighted local comparison but NOT established as density-robust magnitude, nor as a southern or universal mechanism. High tail not supported. CA all local raw low -.030991, observer -.026493, density -.090090 (proportion units), descriptive only because 8 blocks.
CV Australia local support 399/58, 457 records/3 strata, low raw/observer/density differences -8.215/-9.341/-7.494 pp, high -2.392/+6.413/-18.994 pp; descriptive. Southern South America has 245/926 local observations but only 2 strata, Africa 246/261 with 2 strata; no regional fit under frozen support gate. This is a substantial distinction from the previous absence of geographic cell pairs: actual nearby comparisons exist but independent spatial replication is still insufficient for the planned region-level inference.

## Decision and next focused question
Do not claim hemisphere-specific convergence or common high-saturation selection. Retain old cell results as distinct sensitivity, not confirmatory evidence; raw phenotype analysis is active as requested. Most defensible signals: (i) pooled CV small negative within-destination geographic association; (ii) local low-chroma reduction under record weighting, attenuated after density weighting; (iii) geographical heterogeneity and lack of robust southern-specific effect. Current evidence does not establish genetic lineage/bridgehead history, fitness, ancestry, causal climate effect or true individual-level trait change. Avoid using significance in one scope vs another as a direct difference test. A focused next audit of the pooled geographic association would vary destination omission and native reference coverage at original record level, rather than search for a southern P value. No new models in this integration, no manuscript/poster/main changes, no protected record export.
