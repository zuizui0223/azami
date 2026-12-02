# Analysis | V14.3 reproducibility entry point

The current GEB working article is V14.3 (2026-12-02), with two parts and four results. Its scientific estimates are frozen from V13.2. See the [main result crosswalk](../manuscripts/v5_two_part_20261126/V14_3_RESULT_CROSSWALK_20261202.md) for controlling estimates, inference and cohort definitions.

## Current analyses

| Main result | Evidence |
| --- | --- |
| Part I / 1: climate-associated resemblance | [Native seasonal-climate results](v5/results/native_seasonality/RESULTS_JA.md) |
| Part I / 2: rainfall–head angle and precipitation seasonality–chroma | [All signed coefficients](v5/results/native_seasonality/v5_signed_pairs_seasonal.csv) · [collinearity](v5/results/native_seasonality/v5_seasonal_collinearity.csv) · [signed contrasts code](v5/signed_pairs.py) |
| Part II / 3: climatic occupancy and shared trait space | [Current inference](../manuscripts/v5_two_part_20261126/CURRENT_INTEGRATION_STATUS_20261201.md) · [Gaussian trait intervals](../manuscripts/v5_two_part_20261126/part2_direct_trait_hypervolume_intervals_20261201.csv) |
| Part II / 4: chroma redistribution | [Direct marginal endpoints](../manuscripts/v5_two_part_20261126/part2_direct_marginal_20261201.csv) · [scientific SI](../manuscripts/v5_two_part_20261126/V13_2_SUPPORTING_INFORMATION.md) |

Result 2 is a main-text result, not a supplement; its taxon-pair-centred geographical contrasts remain exploratory, with pointwise intervals. Do not mix correction families, analysis cohorts, novelty definitions or hypervolume denominators.

## Reproduction and restricted inputs

| Replay | Entry script | Verified scope |
| --- | --- | --- |
| Part I | [v143_part1_replay_audit.py](v5/v143_part1_replay_audit.py) | Seven original tables / 240 rows |
| Direct marginal endpoints | [v143_part2_marginal_replay.py](v5/v143_part2_marginal_replay.py) | Four endpoints |
| Primary Gaussian hypervolumes | [v143_hv_replay_audit.py](v5/v143_hv_replay_audit.py) | Four point-estimate comparisons; not a fresh full bootstrap replay |
| Conditional curves | [v143_curve_replay.py](v5/v143_curve_replay.py) | Frozen conditional estimates and uncertainty |

[All four replay jobs succeeded](https://github.com/zuizui0223/azami/actions/runs/46831457051). The initial archive failure was repaired: [five saved assets verified](https://github.com/zuizui0223/azami/actions/runs/46834832283) in the unpublished author-only GitHub draft. The [licence census](https://github.com/zuizui0223/azami/actions/runs/46814429537) is complete. Public redistribution and anonymous reviewer access are pending. Scripts are not a credential-free public rerun package; do not expose keys or restricted intermediate data, or change archive visibility. Numerical replay does not validate original biological measurements.

## Historical and shared work

The [V4 analysis README](v4/README.md), [24 October scientific freeze](v4/FINAL_V4_BIO18_HOLM_LEGO_FREEZE_20261024_JA.md), and [V4 source-verified results](v4/results/) preserve the original S1/S2 families and H3c extension. They are not the current paper structure. [Earlier Chapter 1](ch1/) and [legacy V2/V3](../legacy/README.md) remain for provenance. The [historical runbook](../docs/REPRODUCIBILITY_AND_SUBMISSION_RUNBOOK.md) and [repository map](../docs/REPOSITORY_MAP.md) describe earlier stages; the V14.3 crosswalk governs current work.
