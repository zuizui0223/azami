# Analysis | GEB v51 reproducibility entry point

The current working paper is [GEB v51](../manuscripts/integrated_v4_20261218/GEB_v51/README.md), with streamlined December 25 v49 prose, the original v42 cohorts and [R3 containment and cell ranks](axis_reanalysis/hv_results/README.md). The outline geometry alone has been corrected; original angle/chroma and historical complete-case targets remain, as do the original R1/R2 estimators. [Verified aggregate tables](../manuscripts/integrated_v4_20261218/GEB_v42/aggregate/) and [replay code](axis_reanalysis/) supply the cohort and baseline estimates. R1/R2 runs and R3 run are linked in the v42 package. Figure 1 is methodology, Figure 2 sampling scope, and Figures 3–5 report R1–R3. The primary 1° R2 intervals are conditional pointwise intervals (only chroma passes Holm15); the original exterior-volume receipt was not reproduced and that historical sensitivity is not a v42 result. No raw private observations or keys are redistributed.

## Adopted regional regression

[Production entry](axis_reanalysis/adopt_r2.py) · [Compact projection](axis_reanalysis/r2_compact.py) · [Verification run](https://github.com/zuizui0223/azami/actions/runs/52455841669)

The regional analysis asks whether traits track local climate within taxa that share climatic conditions across regions. Sampling eight occupied cells per taxon limits the advantage of a well-sampled taxon in finding partners. Climate similarity determines which taxa contribute, while all eight sampled cells of each qualifying taxon inform its within-taxon gradient. This estimates a weighted common slope, not a test that every taxon responds alike.

For each draw let d be a taxon's number of eligible partners and P the number of eligible pairs. After centring within each taxon, the cross terms between endpoints of a Cartesian cell comparison sum to zero. The remaining within-taxon cross-products enter with weight d/(8P). Pool these across 24 draws before solving for the five slopes for each trait. The projection drops common factors that cancel on both sides. The same draws supply Figure 4 and the taxon-specific summaries. The section, taxon and spatial covariance is propagated through the cell weights, conditional on the sampled design.

Run [v51-r2.yml](../.github/workflows/v51-r2.yml) via workflow dispatch to compare against direct Cartesian contrasts and the frozen v42 tables. The authenticated source artifacts must be available. All 24 draws qualified, with 56 of 63 taxa contributing. The check covers all 15 slopes, intervals and probabilities, the 30 Figure 4 bins and three taxon direction summaries. These checks establish computational equivalence for the fixed draws.

<details>
<summary>Historical V14.3 analysis and reproduction notes</summary>

# Analysis | V14.3 reproducibility entry point

The current GEB working article is V14.3 (2026-12-02), with two parts and four results. R1 and R2 were adopted on 9 December 2026; R3/R4 retain the V13.2/V14.3 numerical archive. See the [main result crosswalk](../manuscripts/v5_two_part_20261126/V14_3_RESULT_CROSSWALK_20261202.md) for controlling estimates, inference and cohort definitions.

## Current analyses

| Main result | Evidence |
| --- | --- |
| Part I / 1: hierarchical variation and climatic distribution correspondence | [Adopted R1 lock](v5/R1_ADOPTED_WORKFLOW_LOCK_20261209_JA.md) · [R1 text and figure](../manuscripts/r1_adopted_20261209/README.md) · [Sensitivity results](v5/results/r1_measurement_support_validation/RESULTS_20261209.md) |
| Part I / 2: precipitation and radiation–head angle, precipitation seasonality–chroma | [Adopted regional R2](v5/V143_R2_FINAL_WORKFLOW_LOCK_20261209_JA.md) · [All 30 coefficients and conditional intervals](v5/results/v143_regional_covariance_sensitivity/r2_regional_intervals_log_precision.csv) · [Original intervals](v5/results/native_seasonality/v5_signed_pairs_seasonal.csv) |
| Part II / 3: climatic occupancy and shared trait space | [Current inference](../manuscripts/v5_two_part_20261126/CURRENT_INTEGRATION_STATUS_20261201.md) · [Gaussian trait intervals](../manuscripts/v5_two_part_20261126/part2_direct_trait_hypervolume_intervals_20261201.csv) |
| Part II / 4: chroma redistribution | [Direct marginal endpoints](../manuscripts/v5_two_part_20261126/part2_direct_marginal_20261201.csv) · [scientific SI](../manuscripts/v5_two_part_20261126/V13_2_SUPPORTING_INFORMATION.md) |

For routine R1 reporting, run `python -m analysis.v5.r1_adopted_report --check`. This checks immutable aggregates, figure values and retained sensitivities without protected inputs or refitting. [Adopted workflow](../.github/workflows/v143-r1-adopted.yml) offers optional pinned-source replay.

Result 2 is a main-text result, not a supplement; the 1° primary and 5° coarse-support regional contrasts remain exploratory. The radiation–angle interval excludes zero only at 1°, and historical Holm30 = 0/30. For routine reporting and Figure 3, run `python -m analysis.v5.v143_r2_report_frozen --check` and `python -m analysis.v5.v143_r2_figure3 --check`; both use frozen aggregates only. [Figure 3](../manuscripts/v5_two_part_20261126/figures/Figure_3_adopted_R2.svg). Do not mix correction families, analysis cohorts, novelty definitions or hypervolume denominators.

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


</details>
