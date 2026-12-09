# Part II — verified regional TPD and reporting decision (2026-12-09)

## Execution and audit
[Run 48318146385](https://github.com/zuizui0223/azami/actions/runs/48318146385), job 148353064285, head de26ec497862770a28cb0138ab2eee3361cd731f: SUCCESS all steps, including exact regional R climate replay and source-free probability/aggregation tests. Aggregate artifact 16294475402 (70,309 bytes); independently downloaded SHA256 6c203e66b992769ba262f6b54a26c702e5c770c1f3fecaca86a9f3cca3c764c0 matches API, ZIP CRC pass on all six members. Receipt COMPLETE; all 720 previous regional empirical contrast rows checked by execution, exact 161089 eligible joint source observations and 84654 introduced observations. Independent aggregate inspection: 16 support, 280 TPD, 28 numerical diagnostic, 560 balanced proposal-half, 1452 marginal curve rows; unique keys, overlap + TV = 1 to 4.6e-15, TV minus product TV identity to 2.1e-16, signed marginal density identity to 1.5e-16. All 200 supported interval rows retain 399 draws; 80 descriptive-only rows lack intervals. Two unsupported CA pioneering comparisons have support records but no TPD estimates. No raw independent refit.

Numerical integration: across all 28 estimable weighting specifications minimum local importance ESS 1524.83 (gate 100), no stratum below gate; pooled minimum ESS 12461.58. Unnormalized local masses range .949639–1.038831, pooled .993564–1.006165; normalized integrals used. Max balanced proposal-half difference in TV .005159, non-product change half-L1 .008970. These diagnose quadrature error, NOT biological sample sizes or measurement precision.

## Primary R4: same regional Stability support, 200 km background
Observer-balanced, equal stratum/arm weights, original five-axis climate labels, native z-scale h=.5; all observation values retained. Gaussian KDE implementation of TPD framework, not the R TPD package. CA = C. arvense, CV = C. vulgare.

| Metric | CA (6521/6711 observations; 10 blocks) | CV (8572/6088; 16 blocks) |
|---|---:|---:|
| Mean within-stratum TPD overlap | .749859 [.656519,.830141] | .669303 [.559121,.762450] |
| Mean within-stratum TV | .250141 [.169859,.343481] | .330697 [.237550,.440879] |
| Pooled TPD overlap | .896582 [.761321,.914098] | .901696 [.779969,.903269] |
| Pooled equal-stratum TV | .103418 [.085902,.238679] | .098304 [.096731,.220031] |
| Mean within-stratum product-marginal TV | .193511 [.121465,.292317] | .229779 [.159947,.313289] |
| Mean within-stratum non-product change half-L1 | .194712 [.126214,.271040] | .290564 [.205776,.386981] |
| Mean within-stratum joint minus product TV | .056630 [.019625,.089924] | .100918 [.074438,.132965] |
| Pooled product-marginal TV | .076030 | .062158 |
| Pooled non-product change half-L1 | .084519 | .085661 |
| Pooled joint minus product TV | .027388 | .036146 |

All intervals 95% conditional spatial-block bootstrap, not simultaneous and not two-way observer/block TPD inference. TV is nonnegative and upward-biased under finite samples; positive bootstrap intervals do not test equality. Minimum observations in a primary stratum/arm CA21/1, CV5/3: sparse groups retained at equal mass. Importance ESS is integration precision, not biological replication. Direct tests of the species difference, local-pooling gap, or independence changes are absent. No claim of regional biological sorting or directional selection proved.

The local minus pooled TV point difference is .146723 (CA), .232393 (CV); every one of 28 comparison/weight specifications has local TV >= pooled TV (gap .079276–.238148). Exact integration satisfies this inequality by convexity, so this is not an independent hypothesis test. Observed differences are consistent with cancellation of heterogeneous signed density contrasts across strata; finite-sample variability may also produce this pattern. "Pooled" refers only to the retained equally weighted strata, not a global population census. Mean local TV is not the proportion of individual plants changing.

## Fixed sensitivities, observer / record weights
| Contrast and background | CA within / pooled | CV within / pooled |
|---|---|---|
| Stability core95, 200 km, observer | .250141/.103418 | .330697/.098304 |
| Stability core95, 200 km, record | .242102/.100376 | .311561/.096729 |
| Stability core95, full WCVP, observer | .246225/.101087 | .312425/.100305 |
| Stability core95, full WCVP, record | .239662/.098398 | .294920/.097455 |
| All core95, 200 km, observer | .286992/.125974 | .344804/.135086 |
| All core95, full WCVP, observer | .285417/.125982 | .343206/.135470 |

Expansion comparisons: CA .494438/.408129 (200 km) and .346559/.245357 (full WCVP), only 3 blocks each, descriptive. CV .367594/.177362 (9 blocks) and .417409/.179261 (12 blocks), pointwise intervals wide. Pioneering: CV .360364/.198401 (6 blocks), .460009/.317720 (4 blocks), descriptive only; CA insufficient. Do not treat cross-category TV magnitudes as novelty gradients or compare different supports as replicated effects. All 280 rows remain in artifact. Prior nulls/unsupported tests unchanged.

## Signed probability changes and Figure 5
Original empirical CDF and low/mid/high event probabilities remain primary interpretation of direction. Smoothed marginal curves are separate descriptive functions over [-3,3] native SD and not renormalized over the displayed range. CV chroma difference most negative on displayed grid near z=-1.55, most positive near -.35; this complements the already verified low-tail deficit (within Stability -.053298; two-way interval [-.122939,.016342]). CA low-chroma probability remains uncertain. Display all six species x trait marginal KDE curves with both group lines, and mean within-stratum / pooled 3D TV with conditional pointwise intervals. No new threshold tests. Product-marginal and non-product summaries in SI. Absolute magnitudes are not additive shares; non-product difference can change with margins even if the dependence mechanism is unchanged. No inferred selection modes or trait integration change.

## Final method disposition
Retain original R hypervolume R3 (geometric sharing CA .983080/CV .815296) alongside previously verified raw TPD overlap .950650/.956007 as complementary distinct estimands. Adopt regional TPD framework as R4's distribution description on the fixed main support, empirical 24 endpoints and CDF for direction, local/pooled TV side-by-side, retain uncertainty and finite-sample caveat. Figure 4 unchanged in its underlying estimates. Figure 5 draft prepared from the verified aggregate; no additional raw fitting, new null/permutation test, reweighting, bandwidth or threshold search. Existing PR213–215 analyses remain SI with distinct supports. Independent photo/phenophase/fitness validation unresolved. This is descriptive observation-level distribution structure, not genetic, adaptive or causal invasion evidence. Main and author-side manuscript/figures unchanged.
