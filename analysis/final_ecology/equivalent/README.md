# R2 as one weighted within-taxon regression

[Workflow run](https://github.com/zuizui0223/azami/actions/runs/52455155508) · [Compact implementation](../r2_compact.py) · [Equivalence test](../r2_equivalent.py) · [Full comparison](comparison.csv)

## Suggested Methods wording

We aggregated observations to 1° cell medians and sampled eight cells per taxon without replacement in each of 24 draws. Taxa from different geographic sectors qualified as climate analogues when at least three cell combinations met the five-variable climate distance threshold, spanning at least two cells per taxon. Within each qualifying draw we centred the five climate variables within taxon and weighted each taxon by its number of qualifying partners divided by the number of qualifying pairs. We pooled these weighted within-taxon contrasts across draws to fit a common slope for each climate variable and trait. We propagated the fitted section, taxon and spatial covariance through the regression weights, retaining the dependence arising from repeated use of cells. Intervals are conditional on the sampled design and the fitted covariance.

## Why the reduction is exact

For endpoint taxa i and j with m cells each, centring the Cartesian differences gives the difference of the two centred endpoints. Summing the cross-products over all m² combinations cancels the two cross terms because the centred columns each sum to zero. Each endpoint cross-product occurs m times. Summing over eligible pairs therefore weights a taxon by its degree. Analogue cells determine pair eligibility. All eight drawn cells in each eligible endpoint enter the slope.

The archived implementation already used this identity. The compact module batches the climate comparisons for all cross-sector candidates per draw, accumulates one cell-by-predictor array W and solves the five-dimensional system once for all cell weights. With X and Y stacked by taxon, the projection is L = (WᵀX)⁻¹Wᵀ and slopes are LY. The common factors for draw count and cells per taxon cancel. Splitting L by taxon makes it compatible with the unchanged covariance code. The random seed, sector gate, order of sampling and denominator per draw are retained. Batching uses more temporary memory than the pair loop.

The audit runs both implementations on the same inputs, compares weights, full slope covariance matrices, estimates, standard errors, 95% intervals and p-values, and checks the archived direct Cartesian calculation. It uses one shared covariance fit per trait and panel. Direct expansion is for verification only. The historical measurements use the legacy geometrically corrected outline. GrabCut updates outline, chroma and completeness jointly. The two panels differ in eligibility even though angle measurement is unchanged.

## Audit results

Both jobs passed all comparisons. All 24 draws qualified per panel. Of 63 taxa entering covariance estimation, 56 contributed to main slopes and 55 to GrabCut slopes. Main had 153,527 observations in 7,112 cells. GrabCut had 154,462 observations in 7,139 cells. All six covariance fits converged. One parameter was at a bound for main chroma and each outline fit.

The maximum absolute difference across estimates, standard errors, interval endpoints and p-values between compact and archived code in this run was 6.67 × 10⁻¹⁶ or less on main and 1.00 × 10⁻¹⁵ or less on GrabCut. Compared with separately archived tables, maximum differences were 1.02 × 10⁻⁸ and 1.12 × 10⁻¹⁵ respectively. The largest cell weight difference was 1.39 × 10⁻¹⁷ or less on both panels. Single-run projection times (archived → compact) were 0.181 → 0.049 s and 0.207 → 0.071 s respectively, excluding data preparation and covariance fitting.

| Association | Main β (p) | GrabCut β (p) |
|---|---:|---:|
| Annual rain → angle | +0.116 (.0423) | +0.046 (.4356) |
| Radiation → angle | −0.184 (.0186) | −0.109 (.1680) |
| Rain seasonality → chroma | +0.201 (.000745) | +0.118 (.0473) |
| Mean temperature → chroma | −0.045 (.5747) | −0.111 (.1573) |

No other association met the nominal .05 threshold. With Holm adjustment across 15 slopes per panel, only main rain seasonality → chroma remained significant. This is computational equivalence for the historical draws, not independent replication or evidence of stability across draws.
