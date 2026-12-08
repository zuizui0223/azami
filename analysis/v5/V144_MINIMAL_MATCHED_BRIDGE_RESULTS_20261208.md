# V14.4 minimal revision: matched legacy design and representation bridge, 2026-12-08

Author request: retain V14.3 four equal-priority biological questions and change only necessary methods and variables. This executes the first matched-support/representation/uncertainty bridge from V143_MINIMAL_REVISION_PROPOSAL_20261208.md (53e83b6ecbebb1e3deca717665d44237eb61a8e2). No new predictors, no outcome-driven radius choice, no new prediction model. Existing V14.3 and main unchanged. The earlier continuous local-field/null results remain valid for their distinct restricted support/estimands.

## Authentic input and exact design gates

Reuse already authenticated private S1 157822 observations /242 accepted taxa and 395257 joint-complete heads /155209 observations; S2 original 297622 wild focal observations, exact original metadata, measurements, five climate pixels and availability-background arrays. All old climate scales, 5 environmental axes and 1/5-degree cell aggregation/rarefaction design for Part I; Part II original observer/coarse-cell deduplication (144178 before complete-case filtering), native background weighting, cell assignments, thresholds and matching. Recomputed original PCA-env D exactly CA .47393796854546466, CV .4424543915282124. Original complete records 18505/22269 CA, 13115/25532 CV, native/introduced cells 1366/860 and 1113/1139; novel cells 30/190; matching 457/338 climate range pairs, 30/146 geographic novelty pairs all pass. The old R4 four chroma endpoints, bootstrap quantiles and low-tail sign-reversal P values reproduce to displayed precision. The older archived results remain the benchmark; no need to repeat all source restoration.

## R1 and R2: identical legacy estimands and common support

Keep original taxon/cell eligibility (>=40 records, >=8 cells), 8 cells sampled per taxon and 24 draws using seed 20261109, original 3 sectors and analogue RMS threshold .9/sqrt(3). Old global z scale from original cell sample, equal taxon weight, fixed for common-support representations. A original full eligible legacy sample, B remove observations without jointly usable same-head measurement and reapply original taxon/cell gates, C same B sample replace domain-wise observation medians by medians of jointly complete heads then cell medians. Within B/C the exact same draw cells and environmental masks; across A/B draw membership can change, not a pure fixed-cell difference. Original 1deg 63 taxa/7117 cells/153843 obs, common 63/7093/151369; original 5deg 31/814/132998, common 30/806/130572. R1 direct all-pairs minus analogue observed distance reduction, NOT original observed-minus-mean-permutation excess. The population expected contrast under the legacy exchangeability null is zero, but no new exact permutation P reported. R2 original signed cross-taxon pair-centered multivariable coefficient on all 64 sampled location dyads of eligible species pairs.

| Result | Scale | A | B | C |
|---|---|---:|---:|---:|
| R1 within joint center | 1deg | .083954 | .091833 | .090932 |
| R1 within joint center | 5deg | .238610 | .280830 | .222053 |
| R1 among joint center | 1deg | .030485 | .020692 | .007344 |
| R1 among joint center | 5deg | .066621 | .131290 | .100117 |
| R2 annual rain / angle | 1deg | .117065 | .120409 | .081005 |
| R2 annual rain / angle | 5deg | .182860 | .168670 | .142053 |
| R2 precip seasonality / chroma | 1deg | .205943 | .196835 | .201495 |
| R2 precip seasonality / chroma | 5deg | .226287 | .224424 | .214121 |

R2 archived point values reproduced at original precision. R1 old observed values closely match reported excess but are not exact same statistic. All directions retained in C. Full 138 rows include separate R1 marginal trait distances and all R2 coefficients.

Dependence sensitivity B/C: 499 shared exponential taxon-node multipliers and crossed taxon/20-degree geographic endpoint multipliers; point estimate exactly verified to 1e-10 against previous point bridge for every center/coeff. Fixed cells/draws/standardization/analogue masks, reweight cells and taxa, recompute within-pair centered regression moments. Crossed weights apply same block draw to repeated cells/endpoint occurrences (product for two endpoints); conditional multiplier sensitivity, NOT a formally calibrated spatial permutation test, fitted spatial random field, observer-balanced or phylogenetically corrected estimator. Pointwise 95% intervals, not multiplicity-adjusted confirmation. Also R1 full-head 27-bin empirical TV contrast (fixed native equal-taxon observation q20/q80 cutpoints, equal photo/head within obs, equal obs within cells), distinct unit; sampling noise and cell size may affect TV. No observer-disjoint comparison in this stage.

| C, crossed taxon/geographic weights | 1deg estimate [95%] | 5deg estimate [95%] |
|---|---|---|
| R1 within joint center | .090932 [.047926,.132069] | .222053 [.109627,.325396] |
| R1 among joint center | .007344 [-.082495,.140037] | .100117 [-.080197,.275364] |
| R1 within full-head joint TV | .025804 [.016111,.032543] | .061722 [.032746,.081940] |
| R1 among full-head joint TV | -.002662 [-.016318,.012199] | .022084 [-.014995,.057424] |
| R2 rain-angle | .081005 [-.022953,.215205] | .142053 [-.131938,.391224] |
| R2 BIO15-chroma | .201495 [.081394,.350369] | .214121 [.042981,.382415] |

Paired C-B center changes: R1 within 1deg -.000901 [-.019311,.010483], 5deg -.058777 [-.186321,-.005097]; R2 rain-angle 1deg -.039404 [-.081491,-.002460], 5deg -.026617 [-.165672,.082866]; BIO15-chroma 1deg +.004660 [-.030841,.041591], 5deg -.010303 [-.039869,.028867]. These are pointwise conditional sensitivity intervals. Thus head matching does affect rain-angle magnitude, but does not reverse it; among-taxon evidence uncertain. Within-taxon realized resemblance and precipitation-seasonality/chroma correspondence remain positive with this design. Cannot infer independent environmental response rather than geography or history; point-estimate conditioning still a separate later bridge.

## R3: same native and novel cells, distribution representation only

Original R3 native and novel cell definitions reproduced; original raw 5D climate volume not refitted, existing archived estimates unchanged. Fixed original native cell-median mean/SD, Gaussian h=.5 SD, 95% HDR, .125 SD numerical trait grid (not geographic grid). Shared within-design numerical grid for all representations; deterministic approximate binned Gaussian KDE NOT exact R hypervolume set estimator (which remains the archival reference). Old full cell median -> old common cell median -> joint-complete head cell median -> all complete heads, equal photo then head per observation, equal obs within cell, equal cells. C support: CA 1363/30 native/novel cells, 18355/165 obs; CV 1109/188,12847/3087. Retain all observed heads in eligible legacy novelty cells, not just label-1 observations. Point estimates only, no new uncertainty.
Directional comparison-volume shared fraction CA .997390/.996853/.978466/.910453; CV .800534/.816987/.813230/.893361. Old R package .983/.815, differences include numerical estimator. Mass overlap CA .737311/.737329/.729871/.783079; CV .819354/.826069/.800701/.838686. Distinct denominators; neither is population genetic overlap. Volume ratio full head .713238/.980016; do not infer biological expansion/contraction without uncertainty. R3 direction remains high repertoire sharing; not 99% universal, especially given 30 CA novel cells.

## R4: original matches, chroma thresholds and paired/block inference
All old endpoints and 3999 draw intervals recovered. Common-support retain exact old match pairs unless one cell has no joint-complete observations; same original native observation q20 CA13.8924436569, CV17.9069342613. Original novelty eligibility uses native support bounds and all 125 original bins occupied. Restrict to original selected observations (including original joint native-support mask for novelty). In head representation retain all jointly complete heads from these observations even if individual values exceed original native bounds: this is the distribution target rather than new head-level trimming. Report as representation sensitivity, not exact same conditional native-bin estimand. Equal cell total weight, equal observations, then equal photo/head. Original 3999 region-endpoint bootstrap for width; original whole-region sign reversals and paired block bootstrap for low-tail frequency; Holm across two species separately for each representation/design.

| Outcome | Species | Old full | Old on common | Heads on common [95% interval] |
|---|---|---:|---:|---|
| Width introduced-native C* | CA | +1.746725 | +1.621046 | +1.412937 [-1.840488,3.935551] |
| Width introduced-native C* | CV | +4.992929 | +5.190650 | +4.679358 [.644086,9.438732] |
| Low chroma novel-analogous pp | CA | -7.090067 | -7.0362 | -5.4137 [-16.5512,2.2065] |
| Low chroma novel-analogous pp | CV | -9.389746 | -9.3303 | -8.5468 [-11.5711,-3.6680] |

Heads range pair counts 456/335; novelty 30/145. CV width original 97.5% interval [.114996,10.980597], common-head 97.5% [-.251076,10.371346], no longer excludes zero at the original two-species interval criterion; CA head [-2.375991,4.449065]. Low-tail heads Holm CA .234375, CV .0078125 (raw CV .00390625). The original direction survives both contrasts, but CA low-tail and CV width weaken; CV low-tail survives adopted two-species correction, conditional on this sampling/measurement definition. No new inference on other traits beyond point estimates. No causal adaptation, no genetic claim.

## Decision and remaining work
Most apparent reversals from the earlier simultaneous redesign were NOT explained by the simple switch to jointly measured heads: all four legacy principal directions are retained in matched-support bridges. Some magnitude/uncertainty changes remain, not evidence all V14.3 claims proven. Prefer V14.3 skeleton and these measurement sensitivities over replacement by extremely restrictive observer-disjoint 100km fields. Next compact bridge: observer weighting/selection and geography-conditioned contrast on exact same cell/pair support, then five vs seven/nine with environmental membership ledger; retain phylogenetic common-subset and independent measurement limits. Do not equate multiplier intervals with full correction of spatial confounding. Need R3 same-support HDR intervals and bandwidth/equal-reference checks, R1 constrained null or geography-matched contrast, R2 direct within-vs-among and genuine tree analyses; biological diversity and observation selection incomplete. No main manuscript changes.

## Outputs and reproducibility
Aggregate archive azami_v144_minimal_bridge_results.zip, 24003 bytes, SHA256 8be9d8dd11036a5d58d052fd224a7502b06898ec0cf6cc40467e08b5a5dbffe6, ZIP CRC verified. Eight aggregate CSVs (138 point R12 /4 support /106 each grain dependence /40 R3 /36 R4 /12 R4 inference /2 focal support). Scripts v144_minimal_bridge.py SHA256 83d2148cf43f11e0c12fc1347b1fc1bbe0a4dd47aa24fd04f19266144b1def5a, v144_dependency_bridge.py 1081d4654d0b8c3e3d14f2dc26166f1728bea20fcd3a00b83212a28599940bab. Local scripts import prior private helper modules and authenticated source arrays, not standalone public reproducibility bundle. No original observation/photographer identifiers, coordinates, taxon keys, keys, or individual measurements exported. R4 Holm column computed separately after script completed. All runs succeeded; no new raw climate acquisition.