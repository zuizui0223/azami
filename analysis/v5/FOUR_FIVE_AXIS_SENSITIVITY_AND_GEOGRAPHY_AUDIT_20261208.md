# Four versus five climate axes: fixed-cohort sensitivity and all-axis audit — 2026-12-08

## Scope
Author requested the same geographic-confounding diagnostic for all climate predictors, and an explicit comparison with/without radiation. Earlier radiation-specific code is not an audit of all five variables. The existing complete four/five-axis joint-field artifacts are used without refitting phenotype models.

## Verified aggregate comparison
Source Part I run 47975791698, artifact 16132457969; Part II run 47976151081, artifact 16133875087. Local ZIP SHA256 and CRC verified in the current review. Among the 240 paired slopes common to both models (4 axes x 2 levels x 15 endpoints x 2 weights), 230 preserve their point-estimate sign. Equal-taxon within: 60/60; equal-taxon among: 56/60; record within: 59/60; record among: 55/60. None of the 10 sign reversals has both individual conditional intervals excluding zero. These are descriptive sensitivity counts, not tests of equality or replication.

### Part I
Identical native records, taxon and section hierarchy, spatial fields, cutpoints, folds and penalty. Probability derivative in percentage points per climate SD; equal-taxon weights:
| Association | Four axes | Five axes |
|---|---:|---:|
| annual rain / among / high angle | +1.302 | +1.760 |
| annual rain / among / high chroma | -3.384 | -4.796 |
| mean temperature / within / high angle | +1.542 | +1.60 |
| mean temperature / among / high angle | -1.730 | -1.87 |
| temperature seasonality / within / high chroma | -2.893 | -2.82 |
| temperature seasonality / within / high outline | +2.086 | +2.11 |
| precipitation seasonality / within / high chroma | +.567 | +.75 |
| precipitation seasonality / among / high chroma | -2.119 | +.79 |

Five-axis radiation high-angle/high-chroma/high-outline pp: within -1.340/-1.122/-0.831; among +1.327/-8.542/+1.275. Radiation among high chroma conditional interval [-9.941,-7.055] pp; strong descriptive association, not verified causal effect. Within high chroma interval includes zero. Within and among are different model estimands and a difference test is not supplied. Original V14.3 within-pair-centered coefficients are not identical to either new estimand.

Conditional log-odds examples (per climate SD), four→five: among rain angle-chroma .450445→.420759; among mean temperature angle-outline -.320100→-.333626; within temperature seasonality angle-chroma -.232857→-.240855; among precipitation seasonality angle-outline .437684→.374791. Point estimates remain directional, no improvement in held-out prediction by flexible joint dependence.

Held-out joint log loss (lower better) space-only/four/five: record 2.947324/2.956530/2.958674; equal taxon 2.883059/2.914558/2.903162. Radiation addition slightly worsens record-weighted loss and improves equal-taxon loss vs four-axis. Both climate models worse than space-only; no paired uncertainty for the direct four/five difference. All nine Part I fits certified.

R1 within-taxon climate-blind field geographic slope .069103→.068769, climate slope -.002530→-.001421; matched climate analogue-control -.000868→-.000457 (both intervals span zero). Observed mismatch slopes and analogue contrasts unsupported in both. Neither axis set restores confirmed climatic convergence.

### Part II
Changing climate axes also changes the PCA-env novelty boundary and observation membership. Separate cohort effect from model adjustment. Raw-core95 four→five: CA novel observations 8235→10182, CV 19744→13536; Schoener D .387117→.528807 and .464045→.572085. Observed 27-category trait probability overlap .937402→.951507 (CA), .929252→.954413 (CV); high repertoire sharing retained.
Local balanced observed low-chroma difference pp: CA -8.896→-.576, CV +.278→-5.185. CA high-angle -5.718→-.569; low-outline -4.360→+6.757. CV high-outline -.101→+5.355. These are definition-sensitive observed summaries, not direct radiation effects. Four-axis and five-axis within-site logOR results do not establish conditional rewiring. Four of 18 Part II fit certificates failed (CA five-axis folds 1/2; CV four-axis folds 0/1); maintain numerical caveat for fitted comparisons.

## All-axis geographic audit
New script analysis/v5/part1_all_climate_geography_audit.py and workflow .github/workflows/v5-part1-all-climate-geography-audit.yml. Run 47986945478 launched; result not yet verified at this checkpoint. Same authenticated source and 157822 joint-eligible native observations, 242 taxon names. All five current climate axes, same spherical geographic projection as the prior radiation analysis. All-taxon equal-taxon weights primary, record weights and mapped/section-equal sensitivities. Decompose climate variance within taxa, among taxa and mapped within/among historical sections; project each climate axis on geography, other axes and both; pairwise climate correlations, VIF, and spatially blocked prediction. Synthetic test checks exact agreement with old radiation projection logic; empirical gate reproduces archived radiation R2 and within fraction. No phenotype refits, no new significance search, no new predictor exclusion from observed results. Geography-explained variance/collinearity does not establish a causal confounder. Part II per-species geographic climate audit is not included in this run; comparisons above refer to already available four/five-axis results. No main/manuscript changes.

## Completed all-axis geographic audit
Run [47986945478](https://github.com/zuizui0223/azami/actions/runs/47986945478), job 147209607974, succeeded; artifact 16135527085, 14937 bytes. Actual downloaded SHA256 48308d4d590f1ee7d121730fa475c9f8611280718dad3043e6eb4cf477ba6e25 equals API digest; ZIP CRC passes. Receipt confirms original decoded source SHA and 157822/242 complete cohort; no phenotype refits. Synthetic and empirical legacy radiation reproduction passed. Independent aggregate check: 90 projection rows, 105 variance rows, 180 climate correlations, 120 holdout rows. R2 and VIF identities within 1e-15, variance partitions within 6e-13.

Primary all-taxon equal-taxon weights:
| Axis | geography R2 within taxon | geography R2 among taxa | climate variance within taxon fraction | geography R2 within-section taxon means (mapped only) | geographically held-out global geography-only R2 |
|---|---:|---:|---:|---:|---:|
| annual rain | .12580 | .57928 | .10565 | .58012 | .42663 |
| mean temperature | .14189 | .44091 | .12041 | .41330 | .11098 |
| radiation | .29330 | .85322 | .09273 | .82760 | .68000 |
| temperature seasonality | .51929 | .80478 | .06371 | .81914 | .63543 |
| precipitation seasonality | .11128 | .53175 | .10873 | .58488 | .07426 |

Geographic prediction uses held-out 20-degree blocks, pooled squared error relative to training mean; not the same estimand as in-sample among-taxon R2. Radiation and temperature seasonality have large geographic dependence even after section centering. For the mapped cohort, among-taxon geography R2 before section centering is .76276/.41836/.90507/.82497/.63579, respectively. Comparing mapped within-section against all-taxon values is not an isolated section effect. Climate variance among sections (mapped equal taxa) .44904/.07040/.53329/.12601/.22559. Among-taxon climate VIF range 1.439–2.202; within-taxon 1.083–1.224; mapped within-section maximum 3.237 (temperature seasonality). Radiation among-taxon correlation with annual rain -.41680, temperature seasonality -.43648 and precipitation seasonality +.56235. All five axes carry pronounced taxonomic/geographic structure; high geographic R2 alone is not a consistent criterion for excluding only radiation. This audit establishes spatial overlap, not causal confounding or identifiability. Record weighting changes rank and magnitude of R2; retain all sensitivities. Recommendation: preserve all five axes as a full specification and four-axis thermal/hydrological focus as a clearly labeled scope sensitivity, report both without selecting favorable signs. No additional fit or manuscript changes.
