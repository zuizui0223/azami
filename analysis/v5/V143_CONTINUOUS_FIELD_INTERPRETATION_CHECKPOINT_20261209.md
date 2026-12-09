# V14.3 continuous phenotype field — validation and result interpretation checkpoint (2026-12-09 JST)

Phase 1 is verified from downloaded aggregate artifact 16252209964, SHA256 c88f36df253bd31fbf9285e824d8df0f244a51bc4b3f9e584df6e27ae369465f, CRC valid, two members. Training 126359 records, test 31463 records/31045 locations/174 taxa, 242 candidate taxa. Common Matérn parameter 27.41007144 km, relative nugget 24.42710017; nominal marginal field fraction 1/(1+tau)=.039328. This is a common parameter of a restrictive separable model, not a geographical grid size or trait-specific biological range.

| Trait | Intercept-only RMSE | Field RMSE | Field marginal 90% coverage |
|---|---:|---:|---:|
| angle | .99396365 | .99449807 | .92180368 |
| chroma | .89082998 | .88708526 | .95501502 |
| outline | 1.03832096 | 1.03649325 | .94344794 |

All prospective gate criteria passed, but prediction gain is small; angle did not improve. No independent human reference labels or population-level validation.

## Phase 2 reporting contract (before seeing output)
Run 48241167127, job 148088309462, is in progress at the source restoration/frozen R1/R2 step. Setup, dependencies, source-free dense GP/latent conditional/response-null checks, and pinned encrypted asset restore succeeded. No result artifact was available at this checkpoint. Live job-log endpoint returned 404; do not infer current numerical results or failure. An incidental repeated phase-1 run 48241134020 was triggered by the source-route edit. The original verified phase 1 remains the reference; no selection among repeated fits. No additional runs triggered here.

1. Verify artifact SHA256/CRC, receipt, 8 unique R1 rows and 15 unique R2 rows, all support and covariance diagnostics. Check conditional and null interval ordering, bank discrepancies, and draw-minus-null arithmetic. For R2 (linear statistic), draw means should approach the field-mean projection subject to Monte Carlo error. No guarantee of such equality for R1 (nonlinear distance).
2. R1 report raw exact-site all-minus-analogue distance, field mean distance statistic, expected conditional field-draw statistic and spatial-null reference separately. Positive difference means climatic analogues have smaller trait distances relative to the all-pair reference. Conditional intervals are latent uncertainty, null intervals are simulated reference distributions. Overlap/nonoverlap is descriptive, not a calibrated p test. Historical V14.3 R1 reported permutation-centered excess (within 1° .0842123/5° .2383692; cross .0309379/.0653296). New raw all-minus-analogue statistic is not directly the same number; compare reference-centered statistics with explicit null differences, not historical significance.
3. R2 report all 15 signed projections with matched raw-location coefficients, field coefficients, conditional draw intervals, delete-taxon intervals, and simulated reference. The R2 projection removes taxon-pair means. Do not compare to V18 species-mean regression as though they estimate the same quantity. V14.3 regional 1°/5° coefficients (.117065/.182860 rain-angle; .205943/.226287 BIO15-chroma; -.090624/-.122855 radiation-chroma) retain original grain-specific scales and supports. New common z units, coordinate support, and pair graph differ; magnitude comparison is descriptive only, not a direct estimate of grid-induced bias. Matched raw-site versus latent-field contrast holds the graph and units fixed, but cannot by itself identify measurement error or causal smoothing effect.
4. If the new results are weak, do not refit fields, select new climate variables, change thresholds or tune scales to recover V14.3. Weak latent association, poor field recovery and support differences are distinguishable limitations. Keep the original V14.3 grid results and V18 covariance sensitivity in PR185. R3/R4 remain unchanged.

The main scientific decision requires actual completed Phase 2 output. The choice of observed-coordinate support avoids grid aggregation but does not imply equal range-area coverage or a map of genetic adaptation. No new analysis or manuscript edit in this checkpoint.
