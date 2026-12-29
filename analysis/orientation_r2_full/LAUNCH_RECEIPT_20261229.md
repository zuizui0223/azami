# Exact full R2 orientation remeasurement — launch receipt (2026-12-29)

- [Cohort restoration](https://github.com/zuizui0223/azami/actions/runs/52474660782) completed successfully; sealed cohort artifact 18125840641 and all 16 sealed input-group artifacts present.
- [Full remeasurement and paired exact R2 replay](https://github.com/zuizui0223/azami/actions/runs/52475072332) launched from commit aab8930d6fa53fba11c3f6f8f14e69ed9354f124; 128 fixed measurement shards (12 concurrent), then aggregation and three fixed analysis arms. At launch no new full-cohort coefficients exist. Shard failures should be diagnosed and rerun, not replaced by partial results.
- 153527 observations, 63 taxa, 7112 taxon-cell units, 264313 distinct archived photos, 551147 archived candidate detections; 4582 exact cached heads reused, 546565 to remeasure. Every original observation had archived boxes. Original 24-draw projection reproduced (56 represented taxa, 106.9583 mean climate-matched taxon pairs per qualified draw).
- The historical point estimates were restored before new result inspection: rainfall-angle 0.11625209648943086, radiation-angle -0.18392312024808383, precipitation seasonality-chroma 0.20128461207468556. These are *original* coefficients, not new results.
- Primary validity-only; ungated and open-flower sensitivity declared in advance. Compare old and new on common measurement-available rows per arm, reapply existing support thresholds and fit the original spatial/section covariance. Report any changed coverage. No selection by ecological significance. Main/v51 unchanged; no physical gravity correction claimed.

## Aggregate roster receipt
```json
{
  "status": "exact_v51_R2_cohort_and_all_archived_boxes",
  "source": {
    "decoded_sha256": "342d78e9a8a960e8d9bdcf0bc2cdacd13bee48214a8b962419d5a71d5aef46ed",
    "source_observations": 313350,
    "quality_eligible_matched_observations": 157822,
    "matched_source_taxa": 242
  },
  "n_obs": 153527,
  "n_taxa": 63,
  "n_cells": 7112,
  "n_heads": 551147,
  "n_photos": 264313,
  "n_obs_with_boxes": 153527,
  "n_obs_without_boxes": 0,
  "n_cached_heads": 4582,
  "n_new_heads": 546565,
  "original_beta": [
    [
      0.11625209648943086,
      0.031425806847927285,
      0.03263391477450837
    ],
    [
      -0.10667326171192319,
      -0.044816018842755004,
      0.03025282655761884
    ],
    [
      -0.18392312024808383,
      -0.09542390156455481,
      -0.0281711470789787
    ],
    [
      -0.074623016560362,
      0.1291259253984279,
      0.03740816270213885
    ],
    [
      -0.04741680398865638,
      0.20128461207468556,
      0.04463975898642899
    ]
  ],
  "support": {
    "qualified_draws": 24,
    "mean_pairs_per_draw": 106.95833333333333,
    "represented_taxa": 56
  },
  "section_mapped": 53
}
```
