# Result 4 — native-support relative-frequency sensitivity (2026-12-03)

**Decision:** the environment-dependent redistribution hypothesis is now connected to the locked Result 3 without relying on the rare outside-support cells. In CV, the original positive chroma tilt and negative curvature persist within the native-supported matched pairs; the angle convexity becomes weaker. The restricted analysis is descriptive, not new multiplicity-adjusted confirmation. CA has sparse local distribution support. No new fitness or genetic inference.

## Audit and fixed cohorts

[Run 47015174482](https://github.com/zuizui0223/azami/actions/runs/47015174482), job 143942738813, source a1cd95b2322d945adae582ce7eac3014db555ae4: success. Artifact 15674779557, 134428 bytes, SHA256 `3d8ffe79b1476b5d307f76bdd14381248078fbc054fe7f09546ecc0ff1e9d28c`. Downloaded archive SHA and CRC checked. All 24 coefficient rows estimated, 1212 curve rows (101 points × 3 traits × 2 species × 2 subsets), 12 shape rows, 4 cohort rows. Original full coefficient/curve replay gate passed. Independent local comparison against downloaded original artifact 15177324704 (SHA256 `4e82494de32ca775f24c5b443430cc3916f50cafdb73a3f622b062b032428bcd`): max absolute difference 4.22e-15 in 12 original coefficients/scales/interval entries and 3.64e-14 across original curve quantities; raw and adjusted P values identical. Local recalculation of exp(bz+cz²) max error 6.66e-16, log-curve differences 2.22e-16; stationary values, support flags, cohort/curve row identities verified. No new subset P values. This is aggregate auditing, not independent estimation from protected raw records.

| Species | Subset | Pairs | Regions | Analogous / novel eligible observations |
|---|---|---:|---:|---:|
| CA | All | 30 | 9 | 813 / 167 |
| CA | Both inside | 27 | 9 | 809 / 158 |
| CV | All | 146 | 14 | 2188 / 2071 |
| CV | Both inside | 130 | 14 | 2005 / 1945 |

Original PCA-core95 climate labels, joint-bin eligible observations, native median/SD scales, pair intercepts and equal cell weight retained. Both endpoints' **cell medians** must lie inside the pinned native 3D trait density boundary. Both Gaussian implementations agree on all paired subset memberships. No rematching, outcome-specific thresholds or changes to Result 3.

## Full coefficients and conditional descriptive intervals

| Species | Trait | Original b | Inside b [pointwise 95%] | Original c | Inside c [pointwise 95%] |
|---|---|---:|---|---:|---|
| CA | Chroma | .305947 | .380406 [-.335557,1.096369] | -.174406 | -.154931 [-.472019,.162156] |
| CA | Angle | -.330475 | -.307447 [-1.092087,.477193] | .010560 | -.019010 [-.843148,.805128] |
| CA | Outline | .656272 | .352384 [-.107201,.811968] | -.311833 | -.159040 [-.342744,.024663] |
| CV | Chroma | .456362 | .447242 [.139600,.754884] | -.165495 | -.209025 [-.347514,-.070535] |
| CV | Angle | .003420 | -.061515 [-.203040,.080011] | .175251 | .125946 [-.001727,.253620] |
| CV | Outline | -.072591 | -.085738 [-.258183,.086708] | .017357 | .020296 [-.034774,.075365] |

Inside intervals are pointwise regional-sandwich t intervals conditional on the selected phenotype-supported sample. Do not report them as new familywise tests, or claim that curvature increased significantly: no direct full-versus-subset coefficient-difference test was conducted. Original CV chroma curvature Holm24=.026367; original b Holm24=.112793; original CV angle c Holm24=.072998. Alternate density-surplus definition did not replicate the chroma curvature. Preserve exhaustive scan nulls and the scoped tail test separately.

## Shape and support

CV chroma: original fitted stationary maximum C*=48.9675 (relative enrichment 1.36973); both-inside C*=44.5548 (1.27028), both higher than native reference median 29.2746. At fixed native q05/q95 endpoints (8.9551,56.1439), original ratios .37374/1.31368 and restricted .34669/1.10696. Both fits have all 101 local grid points supported (both arms ≥20 effective cells and ≥3 effective regions). The maximum is descriptive, not a measured optimum. The lower tail is consistently depleted relative to the native-median reference; do not infer all high-chroma values increase in absolute frequency.

CV angle: original stationary minimum 60.5219°, both-inside 70.6674°. At q05/q95 endpoints (8.3801°,139.8120°), original ratios 1.34790/1.99449, restricted 1.34808/1.44746. Convexity weakens and restricted pointwise c interval includes zero. The high-angle relative enrichment is attenuated; low-angle enrichment remains similar. Both fits have 101/101 supported grid points. This is consistent with the previous tail decomposition: low-angle shifts persist in inside pairs, high-angle shift partly arises outside shared support. No evidence for a definitively disruptive selection regime.

CA chroma/angle have 0/101 supported local grid points in both representations, outline 5/101 full and 0/101 restricted. This is a prespecified descriptive kernel support diagnostic, not proof that the pooled six-term fit is mathematically invalid. Do not make CA's fitted shape a primary conclusion or claim cross-species differences from significance. CV outline supported points 86/101 full,80/101 inside; no clear coefficient pattern.

## Result 3 → Result 4 and hypothesis interpretation

Result 3 frozen: extensive overlap of estimated native phenotypic support with novel-climate occupied trait space and high observed membership. The distinct Result 4 question is whether the same shared repertoire has altered representation. Direct evidence: both species' low-chroma frequencies decline within native-supported matched cells; CV conditional curve also retains positive tilt and concavity. The previous all-pair low-chroma CV Holm12=.0410 is a post-scan scoped family; the broad 144-test analysis has no adjusted support. No new P-values. The restricted contrast cannot be interpreted as independent confirmation because support is phenotype-conditioned. It does show that the observed pattern is not confined to the 13 CV novel-only cells. Selection of neutral or relatively disfavored variants after an environmental shift is a biological hypothesis, not an inference of native neutrality, heredity, fitness, mutation origin or causal selection. A tilted concave observational relative-frequency curve is consistent with a shifted optimum only under strong untested assumptions; it does not establish two separable selection mechanisms. Alternative plasticity, source and founder effects, ecological sorting and photographic measurement remain.

Suggested Result 4 text:
"To assess whether redistribution extended beyond the small novel-only component, we repeated the same conditional relative-frequency model using the original geographic pairs for which both cell medians fell inside estimated native trait support. In C. vulgare, the chroma curve retained a positive linear term (0.447) and negative quadratic term (-0.209; pointwise 95% interval -0.348 to -0.071), with the fitted maximum at C*=44.6 rather than 49.0 in the full comparison. The corresponding angle curvature declined from 0.175 to 0.126 (pointwise interval -0.002 to 0.254). The restricted fits are descriptive sensitivities, not additional tests of selection. These results show that the observed depletion of low-chroma phenotypes and the associated concave relative-frequency profile were not restricted to cells outside native Gaussian support."

Keep the original manuscript and main unchanged until author integration. No additional climate analysis of the 13 cells, no new P search, no source record or manuscript release. See [Result 3 lock](RESULT3_LOCK_RESULT4_BRIDGE_20261203.md), [fixed curve design](RESULT4_SHARED_SUPPORT_CURVE_DESIGN_20261203.md), and [prior direct frequency decomposition](PART2_GEOMETRY_REDISTRIBUTION_INTEGRATION_20261203.md).
