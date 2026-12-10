# Part II — frequency-first redirection (2026-12-10 JST)
Author changes order: diagnose native–introduced trait distribution differences WITHOUT climate-core restriction, then examine recurrence and candidate explanations. R3 geometric climate/trait sharing remains a distinct established descriptive result; do not delete or change any previous R3/R4 analysis. Core95-specific transfer results remain adverse/unsupported. Do not start from climate novelty as a gate for discovery of frequency differences.

## Aggregate-only checkpoint
Reopened actual atlas 16354909785, module/isolation 16357217794, signed profiles CA16356417930 and CV16356882680. All four ZIP SHA256 match previously recorded API digests, CRCs pass. Atlas 421 rows exactly linked to joint module rows on species/support/weight/scale/region/parent; all seven sample count fields identical. Compared all nine marginal frequency categories on six species/destination combinations with >=2 eligible observer-split blocks in PR221. 54 rows joined one-to-one. PR221 uses equal eligible block and observer weights, two halves; atlas uses full eligible observations and cell-observer or record weights. Reference weights and eligibility differ; this is cross-specification robustness, NOT an isolated effect of reweighting the same cohort.
| Trait category | Both PR221 halves negative | All four estimates negative | All four positive |
|---|---:|---:|---:|
| Chroma low | 6 | 4 | 0 |
| Chroma middle | not used | 1 | 2 |
| Chroma high | not used | 0 | 2 |
| Angle low | not used | 0 | 0 |
| Angle middle | not used | 0 | 1 |
| Angle high | not used | 1 | 1 |
| Outline low | not used | 2 | 2 |
| Outline middle | not used | 0 | 4 |
| Outline high | 6 | 4 | 0 |
The low chroma candidate fails negative sign in equal-cell/observer Australasia for both species. High outline reverses in Africa CV (cell-observer) and North America CV (record). No category has a uniform sign in all six groups across all four estimates. Outline middle positive in four groups, not independent of high deficit. Preserve all categories; no selected endpoint promoted as confirmatory. Reproducible aggregate checker audit_part2_frequency_first.py; no protected-data fit.

## One descriptive candidate-explanation screen
TDWG3, all-range atlas (no core95 restriction), 51 CA/76 CV per weight. All nine signed frequency differences and five existing distance metrics, separately by weight (180 coefficients). Rank response and predictor; residualize both against ranks of observer and cell counts, intercept and TDWG1 indicators. Correlate residuals. This is partial-rank descriptive correspondence for each predictor separately, not joint model, independent-region inference or causal identification. Focus summaries for already observed candidates:
| Species | Weight | Outcome | Annual W1 | Flowering W1 | Nearest native km | Within-range 5th-cell distance | Biome TV |
|---|---|---|---:|---:|---:|---:|---:|
| CA | cell-observer | low chroma | -.098 | -.195 | -.191 | -.197 | -.304 |
| CA | record | low chroma | +.098 | -.068 | -.066 | -.410 | -.234 |
| CV | cell-observer | low chroma | -.134 | -.128 | +.001 | +.081 | +.163 |
| CV | record | low chroma | -.070 | -.339 | -.074 | -.235 | +.225 |
| CA | cell-observer | high outline | +.093 | -.102 | +.110 | +.033 | -.058 |
| CA | record | high outline | +.165 | +.015 | +.312 | +.052 | -.158 |
| CV | cell-observer | high outline | +.209 | +.111 | +.235 | +.033 | -.121 |
| CV | record | high outline | -.119 | +.115 | +.039 | -.120 | -.019 |
No common convincing explanatory factor. Distance magnitude is unsigned and cannot distinguish opposite climate changes; no causal ranking or p values. CA isolation association is a species-specific exploratory candidate, not founder identification; CA biome negative vs CV positive also prevents a common explanation. All 180 computed by the audit script; no post-hoc selection of a significant coefficient.

## New main sequence (not yet fitted)
1. Full native–introduced frequency differences on common three-trait definitions, first continuous joint distribution, then all nine marginals and 27 joint classes. Same eligible cohort and reference support for explicit cell/observer, block/observer and record weighting sensitivity; synchronized native and recipient block resampling. Record missingness and geographic support. Identify repeatable signed contrasts, not only significant ones; hold out observer and spatial groups, acknowledge prior outcome access. Do not condition on climate.
2. Explain signed contrasts using signed climate/exposure differences, local geographic isolation and region/source composition. Annual and flowering climate are competing pre-specified blocks; avoid absolute W1 as mechanistic directional predictor. Fit on all supported observations; compare baseline, geography, signed climate and combined models on identical held-out blocks, leave-destination-out only where supported. Use fixed regularization and same response endpoints; no search for positive mechanism. Biotic candidate covariates only on matched mapped support; do not conflate subset change and added predictive information.
3. On native–introduced common covariate support only, decompose observed frequency difference into differences in covariate distributions and conditional response differences. Explicitly report excluded unsupported climates. One possible standardized decomposition for category k: E_I[m_N(X)]-E_N[m_N(X)] plus E_I[m_I(X)-m_N(X)], with all expectations restricted to the defined overlap population, model-fit and reference uncertainty. Cross-sectional statistical decomposition, not causal mediation or identification of founder/selection. Preserve full-range outcome as separate estimand. Native geographically structured pseudo-introduction and source-sampling benchmark before attributing residuals to adaptation. Founder history, genotype, fitness and measurement validation required for mechanism.
Do not rerun climate-core exploration, relax support gates, or modify main/manuscript. The current turn completes an aggregate diagnostic and design only; full signed-covariate model, standardization and pseudo-introduction not yet executed.
