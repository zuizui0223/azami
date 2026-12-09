# Result 1 — descriptive decomposition of the 1-degree cross-taxon depth shift (2026-12-05)

Question: why does the 1-degree cross-taxon point estimate change sign from 8 cells to all cells? Both historical unadjusted and adjusted estimates change sign; all adjusted uncertainty intervals include zero. The depth audit indicates a change in the union of eligible taxon pairs (296 to 469). Separate the within-pair cell sampling effect from the change in composition/weighting of eligible pairs. This is a descriptive diagnostic of the existing estimate, not a new hypothesis test, not a selection of a significant method, and not a change to the poster or manuscript inference.

## Fixed decomposition

Use the same original 63-taxon, 7117-cell 1-degree native roster and standardization, climate threshold, original 24 eight-cell draws, cross-sector rules, original group eligibility and aligned moments. Verify the original eight-cell and full-cell point estimates, pair counts, and both algebraic identities against the completed depth audit (run 47479781068).

Four stages, each using the same aligned geography regression:
A. Original eight-cell draws and their eligible taxon-pair rosters, equal group within each draw and equal draw weighting.
B. Full-cell moments for exactly the eligible taxon pairs of each original draw, preserving their original draw/group weights. This changes only the cell support within the original group-draws.
C. Full-cell moments for the union of the original eligible taxon pairs, with equal pair weights. This changes how frequently already represented groups contribute.
D. Full-cell moments for all eligible full-cell pairs, with equal pair weights. This adds newly eligible groups.

All original eligible cross pairs must be eligible at full depth (monotonic count/endpoints gate). Report T0, Tadj, Q, partial R2, inverse analogue fraction, group counts, and adjacent differences. Also report the raw T0, analogue fraction and mean within-analogue vs all-pair trait distances for original-union and newly eligible groups, using equal group weights. Verify exact raw mixture identity and telescoping changes. Changes in Tadj are an order-dependent accounting decomposition, since regression coefficients are refitted; not an additive causal mediation decomposition. No p-values or new interval family; earlier 3999 bootstraps and uncertainty remain as reported. Aggregate outputs only, no identities or coordinates. No further model/threshold search.


## Two-direction interpretation (author request)

Retain the signed, originally two-sided estimand. Positive T means smaller trait distances in climatic analogues relative to the same group's unconditional pair distances; negative T means larger distances in analogues. These are descriptive relative similarity/differentiation, not evidence of independent evolutionary convergence or adaptive radiation. Different climates with different traits is the complementary positive association, not an independent additional test. Negative T may reflect multiple phenotypic configurations, climate-support selection, geography or other unmeasured factors.

In the same completed-depth decomposition, also summarize the distribution of full-cell group contrasts: positive/negative/zero counts, median, quartiles, and positive/negative contributions to the overall mean. Do this for the original union, newly eligible groups and all groups. Report both raw T and the contrast of trait distances residualized with the **same full-cell pooled geographic coefficients**. The latter averages exactly to the adjusted all-cell estimand; it is not a separately fitted or significant effect for each pair. No identities, new p-values or thresholds beyond a numerical zero tolerance. A mixture of signed effects is not proof of heterogeneous biological mechanisms; formal heterogeneity inference would require an appropriate dependence-aware spatial null and account for group-level sampling uncertainty. Adaptive radiation requires independent phylogenetic and diversification evidence.

Run: [47480764792](https://github.com/zuizui0223/azami/actions/runs/47480764792).


## Completed diagnostic (2026-12-05)

Run [47480764792](https://github.com/zuizui0223/azami/actions/runs/47480764792), job 145550882327, succeeded. [Aggregate artifact 15916116358](https://github.com/zuizui0223/azami/actions/runs/47480764792/artifacts/15916116358), ZIP SHA-256 `026e5f1f2d3cca916a4a13312209ea2ecce8a18aa385ab70af7933efc64c2b5a` and ZIP integrity verified. Both endpoint estimates and counts passed the replay gates.

| Stage | Raw T | Aligned adjusted T | Adjacent change in adjusted T |
|---|---:|---:|---:|
| Original eight-cell draws | .030485 | .034710 | — |
| Full cells, original draw weights | .020731 | .020857 | -.013853 |
| Full cells, old union equally weighted | -.023920 | -.028445 | -.049301 |
| Full cells, all eligible groups | -.067218 | -.058729 | -.030285 |

Of the 469 full-cell groups, 296 were represented at least once in the original draws; 173 became eligible only with full cells. Their mean within-pair analogue fractions are .060309 and .005671, respectively. Raw T is -.023920 and -.141299, respectively. Using the same full-cell fitted geography coefficients in all groups, the corresponding group-averaged residualized contrasts are -.015546 and -.132614. The full mean decomposes into positive contribution +.130043 and negative contribution -.188772. There are 217 positive and 252 negative estimates (none numerical zero); previously represented 146/150 and newly eligible 71/102. These are descriptive signed estimates, not counts of statistically supported convergence/divergence. All-cell adjusted 99.5833% interval [-.211991,.084809] still includes zero. The largest step in this order-dependent accounting is the equal-weighting of the original union; added groups also contribute substantially. More cells alone do not reverse the sign when original draw weights are retained. Full-cell mean inverse analogue fraction increases to 285.448, so sparse climatic overlap and nuisance coefficient sensitivity deserve explicit caution. No adaptive radiation, character displacement, or causal interpretation is established. Original and aligned inferences unchanged.
