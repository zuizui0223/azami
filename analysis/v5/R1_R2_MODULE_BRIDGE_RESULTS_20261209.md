# R1→R2 module bridge — verified aggregate results (2026-12-09 JST)

Run [48254307784](https://github.com/zuizui0223/azami/actions/runs/48254307784), job 148132115824, source eb438ea7f232f8d4dea0f369111c25308e9ca948, all steps succeeded. Aggregate artifact 16260436870, 1969 bytes. Downloaded ZIP SHA256 f61662c9d519b49d1404a022e37214acdb010b3e6df118acb9974e527ac076ef matches API, CRC valid. All four files verified (14 unique decomposition rows, seven subset mean TVs, three mean allocations, receipt). Local independent checks: all 28 interval endpoints agree with reported SE and t(151) multiplier to 2.64e-16, raw/adjusted contributions sum to respective joint r to 5.0e-16, mean allocations sum to joint mean TV exactly. Source replay of four V18 correlations within 1e-8; per-pair allocation identity error 2.22e-16. QMC numerical gates passed. Aggregate audit is not a separate biological replication.

## Matched 157822 records, 242 taxa, 29161 pairs, 152 modeled blocks
All subsets are marginals of the same 3D KDE (h=.5, feature-space quadrature .25), not individually tuned densities. Shapley increments in TV partition per-pair joint distribution dissimilarity across the three observed trait domains; their covariance with climate affinity partitions the original joint-overlap r. Counts use the same historical fixed quadratic log-min/max residual projection.

| Endpoint | Raw estimate [conditional 95% interval] | Count-adjusted |
|---|---|---|
| Joint correlation | .143258 [.082713,.203804] | .052761 [.023717,.081804] |
| Angle allocation | .056428 [.032914,.079942] | .011770 [-.015912,.039451] |
| Chroma allocation | .049628 [.013019,.086238] | .058138 [.006805,.109471] |
| Outline allocation | .037203 [.015703,.058702] | -.017147 [-.050731,.016437] |
| Marginal angle r | .118897 [.073550,.164244] | .032254 [-.002591,.067099] |
| Marginal chroma r | .105038 [.045966,.164109] | .054545 [.011246,.097845] |
| Marginal outline r | .095726 [.058822,.132629] | -.005251 [-.049203,.038700] |

Mean joint TV .61700454 (joint probability overlap .38299546). Mean TV allocations angle .20172514, chroma .25183267, outline .16344673. All subset mean TVs: angle .32289746, chroma .37828565, outline .27369500, angle+chroma .52661426, angle+outline .45443302, chroma+outline .49925990, joint .61700454.

## Interpretation and role
Raw overlap correspondence is shared across the three domains. Under the fixed count adjustment the chroma point allocation is the largest positive component, and its pointwise interval excludes zero; the same direction is present in its ordinary marginal overlap r. Other adjusted pointwise component intervals span zero. No direct component-difference tests, no new multiplicity-adjusted P values; cannot claim statistically stronger chroma effects than angle/outline or established differentiation of outline. Contribution is a signed covariance allocation on the common denominator, not percent explained, fitness, a trait-value slope, or selection strength. Chroma does not prove color pigment adaptation. Count adjustment may remove ecological variation as well as effort. No full spatial or molecular phylogenetic calibration; original nuclear adjusted intervals all span zero. This is an exact descriptive explanation of part of the R1 statistic, not a causal mediation of climate or an independent test of evolutionary convergence.

Use only as one small bridge panel or supporting table between R1 and R2. R1 main statistic remains whole-range joint density overlap (with HDR and count sensitivity), R2 signed within/among directions remain the frozen V18 or explicitly labeled V14.3 regional estimand; R2 PR200 pending. No cherry-picking favorable climate variables because of this allocation, and no further Shapley subset search. R3 and R4 unchanged. Retain all previous positive and null results, and the failed native-to-introduced frequency transfer. No main or manuscript change.
