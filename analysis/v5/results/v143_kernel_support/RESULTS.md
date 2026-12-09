# PR203 empirical result: matched supports and calibrated kernel (2026-12-09 JST)

[Run 48263559422](https://github.com/zuizui0223/azami/actions/runs/48263559422) succeeded (source commit 5908fc79b03f03bd5b4ed322c91cd0f6ba84d281). Downloaded artifact 16263717164, 5276 bytes, SHA256 8c68d134bbf9923165bbc9a6401548e12c706f3600d4f228999ce6bc09bc6d8e, 12 ZIP members, CRC passed. Independently checked all 15 unique kernel keys, three converged fits, 30 interval endpoints (maximum arithmetic error 2.36e-16) and all three unsupported matched receipts. Coefficient and diagnostic CSVs adjacent are log-precision copies; calibration CSV transcribed from verified archive.

## 1. Matched bridge: unsupported, not a null ecological result

Exactly reproduced PR202 adaptive support: 6521 leaves, 55 taxa, 147261 records. On the intersection of eligible taxa in 1°, 5° and adaptive representations of the retained records: 18 taxa / 114539 identical records. 1° 4072 cells, 5° 497 cells, adaptive 5279 leaves. Same 1° taxon-equal scales, sector and section labels. All three scopes returned PROJECTION_GATE_FAILED, zero covariance fits; no slopes or intervals. The current catch groups projection assertion failures; the precise qualified-draw/conditioning gate responsible was not exported. Do not impute zero coefficients or claim the regional geometry effect isolated. Do not relax the gate after seeing the outcomes. A different pairwise-matched cohort would be a separate design, not the planned three-way comparison.

## 2. Kernel calibration and support

26006 candidate observed centers; 6610 common calibration anchors in 115 taxa. The prescribed sum of observer-split trait RMSE and climate heterogeneity decreases with radius. 128 km score .702351 but 24 eligible taxa, below the fixed 25 gate. Among eligible candidates 64 km minimizes score .787969. Other scores 16 km 1.035338, 32 km .851444. Same-observation secondary hash split corroborates the direction of the repeatability change, not independent validation. The score does not estimate an ecological correlation range; its equal weighting, candidate scales, anchor spacing and final coverage gate are operational decisions. Calibration is on replicated common anchors; final circles are disjoint and selected from the full candidate cohort, so calibration and final support differ. 38 eligible taxa, 1545 regions, 94201 observations (59.69% of source), median effective observer count 8.612. 32 mapped taxa, 28 represented in qualifying pairs; 24/24 draws, 52 mean pairs. Kernel standardization is common across radii, not the same as the bridge's 1° scale. Shared observers across regions and measurement error are not fully accounted for.

## 3. Kernel results and comparison

| Relation | 1° historical | 5° historical | PR202 adaptive | PR203 kernel 64 km |
|---|---|---|---|---|
| Rain–angle | .117 [.005,.229] | .183 [.001,.365] | .094 [-.071,.259] | .077138 [-.148924,.303199] |
| BIO15–chroma | .206 [.090,.322] | .226 [.063,.389] | .191 [.002,.381] | .113179 [-.055195,.281554] |
| Radiation–chroma | -.091 [-.247,.065] | -.123 [-.327,.081] | .125 [-.126,.375] | -.039174 [-.233679,.155331] |

All 15 kernel pointwise 95% intervals include zero (0/15). Three covariance fits converged from both starts; angle and outline each have two boundary parameters. No new Holm family or independent replication. Differences in support/standardization mean these are descriptive comparisons, not isolated geometry effects or formal tests of effect differences. Do not conclude absence of effects.

## 4. Decision

Do not adopt the kernel or adaptive design as primary yet. The kernel improves observer split agreement on its common calibration anchors but loses taxon and observation coverage, and it does not establish a more reliable climate-trait inference. The matched bridge is unsupported, so no adjudication of aggregation versus roster effects. Preserve every result including these failures, the historical Holm30 non-support, block sensitivity, and measurement-validation limitation. Existing historical results and manuscript unchanged. Do not expand radius candidates or adjust observer/taxon gates for significance. The main scientific inference remains exploratory; independent reference-image measurement validation is more valuable than another outcome-driven scale search. No further fit launched.
