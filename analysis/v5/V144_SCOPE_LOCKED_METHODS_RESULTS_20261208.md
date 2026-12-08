# V14.4 scope-locked methods sensitivity: original R1–R4
2026-12-08 JST. Implements author scope V144_NO_NEW_RESULTS_SCOPE_LOCK_20261208.md (b45a969b3d5e80f4016b484bd3957dec12ad4abf). No new ecological endpoints, no expansion of manuscript, no change to main. All comparisons retain original five axes, cells, reference scales, common-head support and, where applicable, legacy matching. No independent new data. Previous positive/null results retained.

## R1 and R2: observer and geographic sensitivity on legacy support
63 taxa/7093 cells at 1°, 30/806 at 5°. Original 24 eight-cell draws and eligibility/analogue masks. Within each cell, equal weight to observers instead of records when aggregating observation-level joint-head medians; no new exclusions. 499 shared conditional positive taxon and 20° geographic multipliers. R1 legacy all-pairs minus analogue contrast; separate geographic-matched nonanalogue-minus-analogue comparison, nearest control with reuse within the same taxon/taxon pair, caliper log(1.25) on log(1+great-circle km/100), at least two matched analogues per group. Distinct estimands, not a calibrated permutation or proof of environmental causation. R2 original all-cell signed cross-taxon pair-centered multivariable contrast, with optional signed spherical coordinates (three linear terms). Original record-equal point estimates reproduced to 1e-9. Intervals pointwise, conditional; no familywise inference.

| R1 observer-equal | 1° [95%] | 5° [95%] |
|---|---|---|
| Within, legacy | .086157 [.041839,.126344] | .212321 [.111099,.291867] |
| Among, legacy | .014903 [-.069913,.134357] | .079223 [-.101154,.256799] |
| Within, geographic match | .056651 [-.023308,.148903] | .182847 [-.025481,.339759] |
| Among, geographic match | .003555 [-.107625,.095243] | .108909 [-.035867,.248853] |

Mean groups within/among 55.33/108.08 at 1°, 27.71/53.75 at 5°. Matched analogue occurrences (repeated draws, not independent n) 11568/17235 and 21767/22398 at 1°, 4365/6736 and 8987/9838 at 5°. Mean absolute log-distance mismatch within/among .06627/.00536 and .06388/.01551. R1 geographic matching uncertainty remains substantial, no causal separation.

| R2 observer-equal | 1° | 5° |
|---|---|---|
| Rain-angle, climate only | .094616 [-.011679,.214945] | .152545 [-.148000,.409675] |
| Rain-angle, + spherical location | .098866 [-.017034,.224631] | .176034 [-.160243,.451486] |
| BIO15-chroma, climate only | .210086 [.088354,.346802] | .240618 [.060746,.408524] |
| BIO15-chroma, + spherical location | .197846 [.093116,.320174] | .254991 [.081453,.390952] |

Maximum climate VIF 1.653/2.129 (climate only) and 1.372/1.631 conditional on coordinates. Retain five axes as main comparison; no need to replace solely for collinearity. New spherical adjustment is not a fitted spatial field. R1/R2 original-scale realized and geographic-conditional associations both reported; cannot identify causal contribution of geography by subtraction.

## R3: original novel-climate cells, distribution inference
Same native/novel cells (CA 1363/30, CV 1109/188), fixed original climate novelty classification and native cell-median mean/SD. Actual complete heads, equal photos then heads per observation, equal cells; within-cell equal observer sensitivity. Gaussian binned KDE, h=.5 native SD, 95% HDR directional sharing of comparison volume. Fine .125 SD grid points; .25 SD bootstrap grid passed predefined point tolerance (absolute .02 for overlap/share, relative .05 for ratio). Not exact R stochastic hypervolume. 199 shared 20° geographic block resamples within reference-only/comparison-only/shared membership strata; re-estimate HDR with fixed scale/classification, report 97.5% percentile interval for two-species criterion. Native/novel blocks CA 24/9, CV limited geographic coverage as recorded in CSV. All 199 draws succeeded in all four species/weight fits.

| Species | Fine grid observer-equal share | Coarse bootstrap point [97.5%] | Fine bandwidth .375/.75 shares |
|---|---|---|---|
| CA | .910317 | .914910 [.861965,.982681] | .910376/.931761 |
| CV | .893479 | .896335 [.830152,.921588] | .876161/.914437 |

Record equal coarse shares .914983 [.861890,.982711] and .896256 [.830111,.921519]. Original majority-sharing conclusion supported under this measurement definition and conditional resampling. Do not compare volume fraction to mass overlap or genotype frequencies. Original 5D climate hypervolume results unchanged, not refitted. No nine-axis climate geometry or new native holdout. Bandwidth checks point only, bootstrap coarse approximation assessed at point, not full fine-grid refit.

## R4: original two contrasts, observer-equal
Exact fixed common-head pairs (range 456/335; novelty 30/145), original species q20, same old observation native-bound eligibility for novelty, all jointly measured heads within eligible observations. Equal cells then equal observers within cell. 3999 original-design region bootstrap draws; original whole-region sign reversals for low-tail difference only; Holm across two species. All four record-equal point estimates and 95% intervals exactly matched previous bridge to 1e-9.

| Contrast | CA | CV |
|---|---|---|
| Chroma width, climate-matched introduced minus native | +1.412937 C* [-2.414192,4.449065] | +4.679358 C* [-.251076,10.402094] |
| Low chroma, introduced novel minus analogue | -.053861 [-.165262,.022303], Holm .238281 | -.085529 [-.115783,-.036683], Holm .0078125 |

Width intervals 97.5%, low-tail 95%. CA/CV both retain previous directions; only CV low-tail retains adopted original two-species inference. Observer weights make negligible changes; do not infer true population frequencies or natural selection.

## Phylogeny coverage
Genuine regional nuclear trees mapped by exact species name/concept. At 1° NA 22 matched eligible taxa (21 west, 1 middle), at 5° 8 (7 west, 1 middle). Maximum potential cross-sector pairs 21 and 7 before climate matching, below original minimum 40. Japan 3/2 matched taxa all east, zero cross-sector pairs. No comparable global tree model possible on these panels. Do not graft trees or remove unmatched taxa; retain previous regional analyses separately, acknowledge limitation. R2 pair-centered contrasts remove constant pair means, not phylogenetic dependence of responses.

## Reproducibility and remaining decisions
Aggregate archive azami_v144_scope_locked_methods.zip 29837 bytes, SHA256 df811f8ce817dad523d51e88d3a154f6935ddb555b47431f08c13737115cdabf, ZIP CRC verified. Seven aggregate CSVs (132 R12 rows per grain, 48 matching-support rows per grain, 100 R3, 12 R4, 4 phylogeny coverage) and two scripts + README, not standalone without previous private helper modules and authenticated sources. R1/R2 initial array broadcasting error corrected, successful reruns. R3/R4 all fits completed. No private rows exported. Remaining: original-design spatial-null validation/measurement selection and independent image validation; global molecular tree unavailable. Do not require new ecological outcomes, extra variables, global tree or increasingly elaborate models for all four results to proceed. Main and V14.3 unchanged.