# R4 — verified native/introduced directional support and frequency results (2026-12-09)

## Execution and independent aggregate audit
[Run 48303720905](https://github.com/zuizui0223/azami/actions/runs/48303720905), job 148302497086, head 00d135ebf1e6ca810ff99d51d97abeb463d5a415: SUCCESS, all steps including source-free tests, source authentication/restoration, empirical calculation and artifact export. Aggregate [16285007929](https://github.com/zuizui0223/azami/actions/runs/48303720905/artifacts/16285007929), 9063 bytes, downloaded SHA256 e8c3f6fb16699f4e3207318ee4c1214cc6e652b8d2b278526c242dd057c6b4de matches API, ZIP CRC pass. Receipt COMPLETE. Inspected 8 support, 2 match, 30 climate and 600 effect rows; unique keys, marginal class sum identities and absence of matched-scope intervals passed. No independent raw refit. Both weights and all endpoints retained.

## Support, not a negative biological effect
| Species | Native core/periphery records (classified) | Native geographic pairs / blocks | Introduced analogous/novel records (classified) | Introduced geographic pairs / blocks | Cross-range matched pair-of-pairs |
|---|---:|---:|---:|---:|---:|
| CA | 44916/959 | 20/11 | 30390/10182 | 20/10 | 1 |
| CV | 28852/1707 | 18/7 | 30540/13536 | 31/16 | 0 |

Out-of-grid native/introduced CA 0/5, CV 1/1. Native geographic pairs retain CA 809/206 records, CV 3865/335; introduced CA 2039/3601, CV 6648/2983. Only CV introduced passes frozen 25-pair/8-block/20-per-class gate. Among the fixed local geographic pairs, CA has 3 candidates within both endpoint climate calipers, 1 passes additional direction/displacement gates; CV has zero endpoint-caliper candidates even before directional restriction. The one CA matched pair has 5/2 native and 55/63 introduced records. No matched inference or matched curves in either species. This is support failure under this particular sequential matching design, not proof of absolute absence of analogous environments or different responses. The method first selects geographic matches without phenotypes, so other potential pairs outside that selected set are not exhaustively enumerated; do not relax calipers or seek alternate matches for significance.

## Supported CV introduced-only comparison, different estimand from historical raw/stratum and cell designs
31 pairs, 16 spatial blocks, 9631 observations. Changes are novel minus analogous. Intervals 95% conditional pointwise, not simultaneous; observer balanced within class-cell, not independently held-out observers.
| Endpoint | Equal class-cell | Observer-balanced |
|---|---|---|
| Low chroma | -.086286 [-.143622,-.028950] | -.098681 [-.151690,-.045672] |
| Middle chroma | +.145508 [.005906,.285110] | +.144829 [.008135,.281523] |
| High chroma | -.059222 [-.184690,.066247] | -.046148 [-.170400,.078104] |
| Mean chroma (native SD) | -.023180 [-.206200,.159840] | +.008889 [-.178850,.196628] |
| Chroma linear | +.126118 [-.061058,.313294] | +.188968 [-.008146,.386082] |
| Chroma quadratic | -.236775 [-.439676,-.033873] | -.246738 [-.445142,-.048334] |

The supported descriptive contrast is middle-chroma concentration rather than a uniform upward shift: mean chroma near zero, low tail decreases and middle increases, high tail estimate negative but uncertain. Conditional quadratic frequency-curve stationary values z=.2663/.3829 in native mean/SD units (other traits fixed); not fitness optima, no uncertainty for stationary location calculated. All four angle/outline linear/quadratic intervals include zero under both weights. Among all 30 endpoints per weight, 4 and 5 pointwise intervals exclude zero, respectively, including low-chroma/outline-high joint event in both and low-chroma/angle-low in observer-weighted only. These joint events can change simply because low chroma changes, so not evidence of dependence change. No multiplicity-controlled discovery or independent replication; earlier omnibus and alternative-definition failures retained. This cohort is an additional weighting and geographic-support sensitivity using overlapping original observations.

Unsupported descriptive low-tail changes, not inferential effects: CA native +.129617 / +.125383, introduced +.034580 / +.035707 (equal cell / observer). CV native -.003564 / -.014502. No direct range or species difference test identified. Prior PR179 native heldout-low5 negative quadratic remains a separate, definition-sensitive comparison; not contradicted or confirmed by these sparse annual-core95 pairs.

## Decision
Do not interpret frequency ratio as selection gradient, or compare coefficients across unmatched contexts as a shift of adaptive optimum. R4 CV lower-tail deficit and intermediate-frequency concentration are compatible with a stabilizing-selection-like phenotype pattern, potentially asymmetric, but no evidence of measured fitness, plasticity versus genetic change, or source-history causality. No general directional high-chroma claim. Native-periphery extension remains unidentifiable under the fixed direct design. The existing annual and flowering climate transfer, observer and pseudo-introduction failures remain controlling limitations. Stop this matching analysis without threshold changes. R3 and existing main/manuscript unmodified. New work should require independent population/fitness/source evidence or a distinct, prospectively justified question, not further search on these same endpoints.
