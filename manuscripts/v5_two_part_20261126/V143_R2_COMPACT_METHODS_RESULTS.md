# Result 2 — one regional workflow, two fixed spatial supports

Author-side manuscript handoff. This document supersedes the earlier R2 reporting layout, not the frozen numerical results or the statistical testing family. The proposed 1° primary display and 5° coarse-support sensitivity are a retrospective reporting choice based on geographic detail and coverage, not a pre-registered optimum. R1, R3 and R4 are outside this update.

## Methods

For the native-range analysis, we retained 157,822 observations representing 242 accepted taxon keys with all three photographic traits and five climatic variables. We summarized both climate and phenotype by the median within each taxon × geographic cell. We used 1° cells as the finer regional support (63 taxa, 7,117 occupied taxon-cells, 153,843 observations), with the same workflow applied to 5° cells as a coarser-support sensitivity (31 taxa, 814 taxon-cells, 132,998 observations). Eligibility required at least 40 observations and eight occupied cells per taxon at each grain. Angular cells vary in area with latitude, and eligible taxa differ between grains.

We estimated standardized partial associations of annual precipitation, annual mean temperature, radiation, temperature seasonality and precipitation seasonality with image-referenced capitulum angle, photographic chroma and outline aspect ratio. To preserve the original matched-comparison design, we retained its grain-specific taxon-equal standardization, 24 draws of eight cells per taxon, climate-only cross-sector analogue eligibility and equal taxon-pair/draw weights. Centering all Cartesian cell differences within eligible taxon pairs removes between-taxon mean differences; an algebraically equivalent weighted within-taxon covariance calculation avoids constructing these differences explicitly. We propagated taxon- and known-section-level random intercept/slope covariance and within-taxon Matérn (3/2) spatial residual covariance (Vecchia approximation, 15 predecessors) through the fixed linear estimator. The covariance was estimated separately for each trait and grain; the resulting normal 95% intervals are conditional and pointwise. Original bootstrap intervals and the historical 30-comparison Holm assessment are retained.

## Results

The two water-related associations were positive at both supports: annual precipitation with image-referenced capitulum angle (1°: β = 0.117, pointwise 95% interval [0.005, 0.229]; 5°: 0.183 [0.001, 0.365]) and precipitation seasonality with chroma (1°: 0.206 [0.090, 0.322]; 5°: 0.226 [0.063, 0.389]). Radiation–chroma intervals included zero at both grains. Radiation–angle was negative with a pointwise interval excluding zero at 1° only. Five of 30 conditional pointwise intervals excluded zero, but none of the historical 30 tests survived Holm correction. In the existing geographic-block sensitivity, rain–angle intervals included zero at both grains, whereas precipitation seasonality–chroma remained positive at the pointwise level. Thus these patterns are exploratory regional associations, not independently replicated effects or multiplicity-adjusted confirmation. Other support and observation-level analyses weakened the associations; the two grains should not be interpreted as a pure scale contrast or a universal climate response. The image-referenced angle is not independently validated as gravity-referenced posture, photographic chroma is not pigment concentration, and annual precipitation and its seasonality do not measure exposure during flowering.

## Complete R2 coefficient table

Values are standardized estimates with conditional Matérn pointwise 95% intervals and the historical bootstrap intervals, rounded to six decimal places. The full-precision source tables remain unchanged.

| Trait | Climate axis | 1° estimate [Matérn 95%] | 5° estimate [Matérn 95%] | 1° historical bootstrap 95% | 5° historical bootstrap 95% |
|---|---|---:|---:|---:|---:|
| angle | annual_rain | +0.117065 [+0.004679, +0.229450] | +0.182860 [+0.000692, +0.365028] | [+0.015444, +0.220213] | [+0.021638, +0.339262] |
| angle | mean_temperature | -0.108302 [-0.265213, +0.048609] | +0.119666 [-0.127962, +0.367293] | [-0.312012, +0.100859] | [-0.091857, +0.273847] |
| angle | radiation | -0.190036 [-0.343041, -0.037030] | -0.045034 [-0.265549, +0.175482] | [-0.317830, -0.086872] | [-0.177347, +0.113172] |
| angle | temperature_seasonality | -0.066742 [-0.211349, +0.077865] | +0.175982 [-0.029187, +0.381150] | [-0.192944, +0.054059] | [+0.042335, +0.294078] |
| angle | precipitation_seasonality | -0.047170 [-0.157029, +0.062690] | -0.010494 [-0.168193, +0.147205] | [-0.170143, +0.089017] | [-0.168985, +0.242352] |
| chroma | annual_rain | +0.026978 [-0.092079, +0.146036] | +0.082765 [-0.088037, +0.253566] | [-0.040672, +0.123325] | [-0.013310, +0.204351] |
| chroma | mean_temperature | -0.048101 [-0.203540, +0.107338] | -0.158315 [-0.395565, +0.078934] | [-0.183221, +0.100505] | [-0.414366, +0.026990] |
| chroma | radiation | -0.090624 [-0.246543, +0.065294] | -0.122855 [-0.326547, +0.080838] | [-0.241634, +0.017456] | [-0.313051, +0.071087] |
| chroma | temperature_seasonality | +0.109571 [-0.040970, +0.260111] | -0.089108 [-0.283844, +0.105628] | [-0.054108, +0.240712] | [-0.223482, +0.057283] |
| chroma | precipitation_seasonality | +0.205943 [+0.089850, +0.322036] | +0.226287 [+0.063301, +0.389274] | [+0.066978, +0.347645] | [+0.046377, +0.374684] |
| outline | annual_rain | +0.063116 [-0.045663, +0.171895] | +0.095332 [-0.142955, +0.333620] | [-0.020902, +0.158975] | [-0.129452, +0.231999] |
| outline | mean_temperature | +0.049355 [-0.106605, +0.205314] | +0.017611 [-0.304921, +0.340143] | [-0.081803, +0.176759] | [-0.253232, +0.147924] |
| outline | radiation | -0.046435 [-0.196883, +0.104013] | -0.054408 [-0.333346, +0.224531] | [-0.228685, +0.121682] | [-0.251402, +0.199202] |
| outline | temperature_seasonality | +0.121825 [-0.020957, +0.264606] | -0.044798 [-0.313187, +0.223592] | [-0.038490, +0.254124] | [-0.395621, +0.111149] |
| outline | precipitation_seasonality | +0.048606 [-0.056142, +0.153353] | +0.147770 [-0.069306, +0.364845] | [-0.042249, +0.171194] | [-0.105505, +0.339784] |

No new fitting, resampling or testing was used to generate this table. All 15 trait–climate combinations, both historical grains and both uncertainty summaries are retained. The two grains share observations and are not independent replicates. The full refit did not pass the prespecified numerical-equivalence tolerance; conditional replay using the original fitted covariance did pass. Original coefficients and uncertainty tables are controlling. See the [R2 workflow lock](../../analysis/v5/V143_R2_FINAL_WORKFLOW_LOCK_20261209_JA.md) for implementation and limitations.
