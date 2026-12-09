# V14.3 result-to-evidence routing (2026-12-09 JST)

The integrated design is complete. This is a reporting layer, not a new scientific lock. Preserve V14.3 and the December 7 families; do not reopen scales, rosters, thresholds, outcomes or statistical models. Part II is retained, not rerun. Main, the working Word manuscript and poster are untouched.

| Manuscript result | Fixed reporting route | Supplementary role |
|---|---|---|
| R1, structure of native phenotype variation | A: all-reference within/between trace; original analogue permutations; B/C: direction-neutral distance and geographical-control results | All section sensitivities, all endpoint families, all six PR189 direct hierarchy contrasts |
| R2, signed climate/trait associations | All 30 original all-cell within-pair coefficients, original pointwise intervals, December 7 intervals and Holm30, and fixed-support geographic-block intervals on the same rows | Alternative scopes/specifications. Neither block P values nor a new multiplicity family were calculated |
| R3, phenotype space in novel climates | Existing V14.3 crosswalk and direct trait/climate hypervolume evidence | Occupied climate volume and trait overlap are distinct quantities; no equivalence or ancestral genetic inference |
| R4, phenotype redistribution | Existing V14.3 crosswalk and direct marginal/conditional inference record | Native-analogue vs novel introduced cells are observational comparisons; no demonstrated selection or historical change |

For R1, the original permutation excess is unadjusted for geography. The geography-polynomial binary contrast and matched-analogue distance contrast assess related questions on the same data, not independent confirmations. The C distance slope and axis/context slopes give continuous associations and their environmental dimensions. Preserve all nulls and both grains. A describes regional phenotype variance, not genetic variance. PR189 does not support a common-unit hierarchy difference and does not prove equality.

For R2, the original 499-draw interval and the later 19,999-draw conditional node-bootstrap interval are different uncertainty summaries of the same estimate. The crossed block sensitivity is a third interval, with 1,999 draws; it is not a corrected significance test. Keep all 30 rows, including non-water predictors. In the global December 7 family none passes Holm30. The two water-related directions remain exploratory; the block sensitivity preserves pointwise support for BIO15-chroma but not annual rain-angle. Do not label all four water coefficients significant. Do not substitute the conditional mapped-section result for the global target.

## Reproduce the reporting layer
Use the three archive filenames and checksums in [V143_DESIGN_EVIDENCE_CHECKPOINT_20261209.md](V143_DESIGN_EVIDENCE_CHECKPOINT_20261209.md).

    python analysis/v5/v143_verify_design_evidence.py ARCHIVE_DIRECTORY
    python analysis/v5/v143_render_part1_evidence.py ARCHIVE_DIRECTORY > V143_PART1_EVIDENCE_REPORT.md

The new renderer was executed on the three actual SHA256/CRC-checked aggregate ZIPs. It generated a 15,724-byte Markdown report with 4 trace rows, 4 original permutation rows, 56 B/C primary rows, all 30 signed primary rows with their three interval columns, 6 hierarchical contrasts and 16 family-inventory rows. All 30 signed estimates agree across the three original/supporting tables. Renderer Git blob 6f4acb31ebe670ff63ab5dbc9f3bfae1f32d749c; local generated report SHA256 a192672346480fc1c5c7ed71b60a71c8f9a5ed713aeb6750cc0183d486aaafd7. The generated report is a local aggregate output; the renderer is committed. No source records or manuscript binary exported.

References: [integrated design](../../manuscripts/v5_two_part_20261126/V143_INTEGRATED_DESIGN_20261209_JA.md), [V14.3 crosswalk](../../manuscripts/v5_two_part_20261126/V14_3_RESULT_CROSSWALK_20261202.md), [December 7 frozen design and results](https://github.com/zuizui0223/azami/blob/10629c2b61bb35bfcc1e9cd089ea9151f7cca9f7/analysis/v5/results/part1_final_frozen/RESULTS_JA.md), [Part II controlling record](../../manuscripts/v5_two_part_20261126/CURRENT_INTEGRATION_STATUS_20261201.md).

Stop after the report reproduces the frozen evidence. Further ecological analysis is outside this reporting refinement.

## Author-confirmed scope and additional regional covariance sensitivity

The final objective is rationalization of V14.3, not optimization of the count of significant tests. Keep its ecological target, regional support, five climate axes, three traits and four-result manuscript structure. V18 is a source of covariance methods, not a replacement scientific question. All its results, including radiation associations and geography sensitivity, and the null PR191/V16.6/V16.8 alternatives are retained with their actual estimands; see section 8 of the integrated design. The three-archive renderer above remains exactly as previously verified. The additional [regional covariance sensitivity](results/v143_regional_covariance_sensitivity/RESULTS_JA.md) supplies a fourth uncertainty summary for every original R2 row, not a new primary test or a reason to select the narrowest interval. Six regional fits re-estimated covariance, 30 original coefficients and bootstrap limits independently checked at log precision. The prior Holm30 family, shared geography-block sensitivity and nulls remain controlling limitations. Do not report the model intervals as multiplicity-adjusted or independent evidence. No new fit or manuscript edit in this integration commit.

## Minimal reporting priorities (author scope confirmation)

Use [the ecological rationale and minimal workflow](../../manuscripts/v5_two_part_20261126/V143_ECOLOGICAL_RATIONALE_MINIMAL_WORKFLOW_20261209_JA.md). Original R2 exploratory pointwise effect estimates and the same-estimand regional covariance sensitivity are the main narrative summaries; include all 30 rows, retain the existing Holm30 non-support and shared-block sensitivity, and do not make them extra rerun or significance gates. This reporting choice follows the original V14.3 manuscript crosswalk, not selective removal of results. R1 and Part II original inference families unchanged. No further coefficient refit or new P-value calculation required. Literature review includes positive and contrary functional evidence and the already completed observation-month rainfall sensitivity; image-axis validation remains the key unresolved measurement issue.

## R2 final workflow decision (author-confirmed)

Use [R2 final workflow lock](V143_R2_FINAL_WORKFLOW_LOCK_20261209_JA.md) for manuscript routing. V14.3 regional signed coefficients with the same-estimand Matérn covariance intervals are the adopted reporting specification; the two water-related associations are the narrative focus, not a reduced testing family. Report all 30 coefficients, original bootstrap and Matérn intervals, existing Holm30 = 0/30, the rain-angle geographic-block non-support and the 1° radiation-angle pointwise exception. No change to input contract, code, estimand, or R1/R3/R4. No new fitting or significance search. This section sets reporting priority over earlier generic descriptions; it does not supersede historical results.

## R2 reduced execution

The routine R2 report uses `python -m analysis.v5.v143_r2_report_frozen` (read-only two frozen tables). The original replay and the regional covariance refit are not routine duplicate analyses. The [reduced execution commit](https://github.com/zuizui0223/azami/commit/ab977d97a58dadb82f3554bb711a981ac05ff7a2) retains all scientific weights and covariance, moves explicit trait dyads to synthetic tests, and requires manual dispatch for any actual-data fit. Original values and limitations remain controlling; no new data fit was performed for this refactor.

## Verified conditional real-data equivalence

[Fixed-covariance replay 48259657430](https://github.com/zuizui0223/azami/actions/runs/48259657430) passed all 30 coefficients and intervals, with max point/interval differences 3.84e-11/5.40e-11 and identical pointwise support inventory. Archive 16262840991 independently SHA256/CRC checked. Full reoptimization run 48258492084 failed its prespecified interval tolerance (max 4.3542e-6, 5° angle) despite matching points and support; retain that failure. The verified reduction is conditional on the previously estimated covariance. See section 7 of the R2 final lock. Adaptive support is a separate fixed experiment [PR #202](https://github.com/zuizui0223/azami/pull/202), not a replacement chosen for significance.

## Final compact two-resolution reporting
The author retains historical 1° and 5° but wants one workflow, not two primary analyses. Display 1° first because it preserves finer geography and broader historical taxon/record coverage; 5° is the existing coarse-support sensitivity, not an independent replicate. This is a post-hoc reporting role, not a new testing family or selection of a biologically optimal grain. Use one 15-row two-grain report, retaining all 30 original coefficients and both uncertainty summaries. The two support-specific calculations are necessary to preserve the two results, but are not repeated for routine reporting. Original Holm30, geographic-block limitations and the 1° radiation–angle pointwise exception remain. PR202/203 alternatives and PR204 observer experiment remain archived; no observer-specific analysis in the paper or supplement per author instruction, no claim of scale/observer robustness and no suppression of material uncertainty. See section 8 of the final lock.

## Single routine reporting entry point

`python -m analysis.v5.v143_r2_report_frozen` produces the complete English manuscript handoff from the two frozen aggregate tables. `--write` regenerates it and `--check` verifies exact output plus the 30-row inventory and coefficient/interval/variance arithmetic. Existing Part I refined Actions runs the report-only check on push; full historical replay is retained but restricted to explicit dispatch. This changes execution and display, not the estimand or historical inference. See final lock section 9 and [generated text](../../manuscripts/v5_two_part_20261126/V143_R2_COMPACT_METHODS_RESULTS.md).

## Grain rationale completed
The four-grain descriptive audit is verified (run 48272228539; [results](results/v143_grain_support/RESULTS.md)). The 1°/5° reporting role is supported by the documented coverage–replication–climate heterogeneity trade-off and Swenson et al. (2012), not an optimized scale or a significance-based comparison. No 0.5°/2° ecological fits; all previous inference and limitations unchanged. The manuscript handoff now contains the rationale.

## Author-approved R2 manuscript interpretation

The adopted R2 includes positive annual precipitation–angle and precipitation seasonality–chroma slopes at both historical supports, and the existing negative radiation–angle estimate (1° −0.190 [−0.343, −0.037]; 5° −0.045 [−0.266, 0.175]). The radiation association is finer-support pointwise evidence only, not a newly tested or independently replicated mechanism. [Updated Methods/Results/Discussion and Figure 3 caption](../../manuscripts/v5_two_part_20261126/V143_R2_COMPACT_METHODS_RESULTS.md) distinguish the protection–presentation hypothesis from causal evidence, cite experimental analogues and counterevidence, and retain all original limitations and coefficients. No observer-split analysis in manuscript or supplement, no additional fit or test. See section 12 of the final lock.
