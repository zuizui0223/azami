# V15.1 — grid-free geographic anchor bridge, retaining V14.6 regional estimand (2026-12-08)

Author objective: refine and unify existing R1/R2 methods, retaining the biological regional question and historical results, not redesign endpoints or select specifications by significance. V15.1 changes only the anchor distribution relative to V14.9. V14.3–V14.6 results are retained; V15.1 is a refinement/bridge and not yet a validated replacement.

## Unified method
Reuse the authenticated 80 taxa/153496 same-head observations, V14.9 numerical standardization, five climate axes and three traits, dominant-sector rule, original analogue threshold, pair support gates, 32 draws of 12 distinct actual coordinates per taxon, and h=32.37041991364314 km. No new h, new outcomes, fine/coarse model split, grid-based selection, or density correction of source-record phenotype measurements.

Define a buffered observed geographic footprint as the union of spherical caps of radius h around distinct observed coordinates for each taxon. Use uniform spherical area inside that footprint, snap to the nearest actual coordinate, reject repeated coordinates within each draw, and choose a representative record at the selected coordinate. A deterministic maximal h-separated cover provides an efficient proposal mixture of equal-area 2h caps; accept candidates in the footprint with inverse proposal-overlap multiplicity. This generates uniform area before snapping and distinct-coordinate conditioning. The footprint is a sampling proxy, not actual occupied land area, true range or sampling-effort estimation. The h-cap union can include water/unoccupied land; isolated records receive more geographical opportunity, so coverage and local support are reported. This is not exact reproduction of the historical equal-cell target. Footprint RNG fixed at 20261359. No coefficient or trait used to choose the spatial target or h. Synthetic cap-area, symmetry and unique-anchor tests passed.

For each selected coordinate, calculate componentwise weighted medians of climate AND phenotype using the unchanged V14.6 Gaussian neighborhood weights exp(-d^2/(2h^2)) truncated at 3h. Same records and weights for all eight variables. All original R1/R2 contrasts and both signs retained. Recompute climate masks and eligibility using the same rules. No claim of evolutionary convergence.

## Coverage
| Quantity | Record-anchor V14.9 | Geographic-footprint V15.1 |
|---|---:|---:|
| Eligible taxa | 80 | 80 |
| Source observations | 153496 | 153496 |
| Distinct centers across draws | 16845 | 11373 |
| Median taxon median anchor NN km | 32.370 | 72.968 |
| Median taxon median local record Kish ESS | 44.469 | 20.728 |
| Mean taxon fraction of centers with ESS <5 | .08166 | .17015 |
| Mean within groups per draw | 60.75 | 67.625 |
| Mean among pairs per draw | 139.875 | 194.000 |

Geographic breadth improves, but local support is weaker; record ESS is not independent spatial n. New median local records 39, observers 25, median proposal-cover centers 51.5, proposal acceptance .230713, max snap 32.369798 km. All 32 draws qualified.

## Dependence-sensitive paired inference
Same 199 shared positive exponential taxon, 40 geographic-block, 54301 observer and anchor weights as V14.9 (RNG 20262698). Refit both climate and trait medians from raw-source weights, fixed h, anchors, point-estimated masks, pair gates and geographic matches. 11063 of 11373 new centers changed in at least one refit. Old 46 estimates and intervals replayed to 1e-9 from prior aggregate checkpoints. New refit point estimates replayed to 1e-9. Optimized R1 calculation verified against the existing method for the point and first two draws in each group. All 138 rows retained (46 old + 46 new + 46 paired differences). Conditional pointwise percentile intervals, not calibrated significance tests, independent replication, multiplicity-adjusted inference, or uncertainty of anchor selection/h/measurement.

| Endpoint | Record anchor | Geographic footprint | Footprint minus record |
|---|---|---|---|
| R1 within joint | .138103 [.115565,.219752] | .133002 [.105311,.181639] | -.005101 [-.068698,.011043] |
| R1 within geography matched | .052784 [-.014804,.136817] | .095739 [-.013389,.172137] | .042955 [-.066150,.093425] |
| R1 among joint | -.047794 [-.115236,.043395] | -.045130 [-.135358,.069324] | .002664 [-.077918,.093281] |
| R1 among geography matched | -.009267 [-.103831,.080066] | -.026953 [-.124658,.051415] | -.017686 [-.113336,.044560] |
| R2 annual rain-angle | .027112 [-.104884,.144364] | .033253 [-.097607,.182290] | .006141 [-.108461,.153943] |
| R2 BIO15-chroma | .061954 [-.088847,.271139] | .117742 [-.032055,.273524] | .055789 [-.067316,.165588] |
| R2 rain-angle + coordinates | .012516 [-.144736,.143098] | .042322 [-.101677,.215550] | .029805 [-.077002,.182062] |
| R2 BIO15-chroma + coordinates | .040164 [-.086528,.192677] | .118880 [-.014535,.240911] | .078715 [-.044893,.194210] |

New within marginal R1 angle .067508 [.046081,.101749]; chroma .059637 [.039301,.086368]; outline .080339 [.053423,.109160]. All among R1 and geography-matched R1 intervals, all 15 R2 and all 15 coordinate-conditional R2 intervals include zero. New region sampling recovers some of the positive BIO15/chroma magnitude, but its paired contrast includes zero. It does not reproduce the old V14.6 .203445 or the V15.0 legacy equal-region initial mass .166434. Do not declare support restored or choose a different footprint/bandwidth after seeing this outcome. V14.4 archived same-head legacy regional BIO15/chroma .201495 [.081394,.350369] (1-degree), .214121 [.042981,.382415] (5-degree) are still valid for their explicitly different historical targets and conditional intervals. Preserve historical results; use V15.1 as a geographic sampling sensitivity, not automatic replacement.

## Decision
Method consolidation is successful as a shared estimator and inference engine, but full empirical equivalence is not established. Keep V14.6's original regional question and the earlier supported contrasts visible rather than overwrite them, and show sensitivity of R2 to the observation-footprint target. No further spatial scale/weight search solely to restore signs. Part II and main manuscript unchanged. Remaining methodological question is the defensibility of the regional target, not how to obtain a small P-value.

Executed aggregate-only ZIP azami_v151_geographic_target_results.zip, 45048 bytes, SHA256 476c114e57d5fea73e0ae28f3c60204f917e307a180d730180409b54407a863c, verified CRC. Exact primary script SHA256 a5178cfa4b96cf32917252509296d046be442ba7fdbff98358e7fbf574ef1a49. Includes 138 paired inference rows, 46 point rows, support/receipt, exact scripts and dependencies and V14.9 aggregate reference. Requires prior private authenticated inputs and V14.9 aggregate checkpoints for full rerun. No private source data, IDs, precise coordinates, keys or checkpoints included.
