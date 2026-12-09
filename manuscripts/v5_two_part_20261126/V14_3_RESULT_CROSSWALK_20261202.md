# V14.3 manuscript / reproducibility crosswalk — 2026-12-02

**Current manuscript version: V14.3, two parts and four results.** The author working Word document is `Azami_V14_3_GEB_two_parts_four_results.docx` (2026-12-02). This crosswalk synchronizes the scientific result ordering and the already archived aggregate evidence; it is not a public manuscript release, an anonymous-review bundle, or a declaration of submission readiness. Historical V13 documents remain unchanged. The 9 December R1/R2 reporting modules supersede their earlier main-result entries; historical V13.2 estimates and R3/R4 remain preserved.

## Part I integrated narrative

[Integrated Part I manuscript](V143_PART1_INTEGRATED_TEXT_20261209.md) combines the adopted R1 and R2 texts without changing their estimates, sample supports, uncertainty assessments or figures. Hierarchical distributional variation and directional regional trait associations are complementary estimands; R2 is not a causal explanation or decomposition of R1. The connection to Part II motivates, rather than establishes, redistribution within a contemporary native phenotypic repertoire. [Editorial scope](V143_PART1_INTEGRATION_NOTE_20261209_JA.md).

## Main-text result order

| Part / result / figure | Claim and frozen aggregate estimates | Controlling evidence |
|---|---|---|
| I / 1 / Fig. 2 | **Hierarchical variation and partial climatic correspondence (9 Dec adoption).** Within-taxon observed variance 70.5% [66.6,74.2]%; whole-range among-taxon density β=.0372 [.0197,.0546]; within-taxon regional β=.0225 [−.0727,.1178], separate conditional block-deletion intervals and estimands. | [Adopted R1](../r1_adopted_20261209/R1_TEXT.md), [Figure 2](../r1_adopted_20261209/FIGURE_2_R1.svg), [supplement](../r1_adopted_20261209/R1_SUPPLEMENT.md), [workflow lock](../../analysis/v5/R1_ADOPTED_WORKFLOW_LOCK_20261209_JA.md) |
| I / 2 / Fig. 3 | **Contrasting climatic associations of capitulum orientation and chroma (9 Dec adoption).** Annual precipitation–angle: +0.117 [0.005,0.229] / +0.183 [0.001,0.365]. Radiation–angle: −0.190 [−0.343,−0.037] / −0.045 [−0.266,0.175]. BIO15–chroma: +0.206 [0.090,0.322] / +0.226 [0.063,0.389], at 1° / 5°; conditional pointwise Matérn intervals. | [Adopted Methods, Results and Discussion](V143_R2_COMPACT_METHODS_RESULTS.md), [Figure 3](figures/Figure_3_adopted_R2.svg), [full 30-row table](../../analysis/v5/results/v143_regional_covariance_sensitivity/r2_regional_intervals_log_precision.csv), [original intervals](../../analysis/v5/results/native_seasonality/v5_signed_pairs_seasonal.csv) |
| II / 3 / Fig. 4 | Native trait space shares the majority of the novel-climate volume in both focal species. C. arvense 98.3% [93.4,99.1]%; C. vulgare 81.5% [73.1,92.0]%. Raw occupied climatic volume ratio 0.912 [0.494,1.708] and 2.158 [1.073,3.466]. 97.5% geographic-block intervals. | [Trait intervals](part2_direct_trait_hypervolume_intervals_20261201.csv), [climate A](PART2_DIRECT_ARVENSE_CLIMATE_RESULTS_20261201.md), [climate V](PART2_DIRECT_VULGARE_CLIMATE_RESULTS_20261201.md) |
| II / 4 / Fig. 5 | Chroma redistribution: matched-range C. vulgare central 80% width +4.993 C*, +14.47% [97.5% interval +0.115,+10.981 C*]; no width support for C. arvense. Lowest native quintile in analogous vs novel introduced cells: 18.44→11.35% (Holm P=.0234375) and 20.26→10.87% (Holm P=.0068359375). | [Marginal endpoints](part2_direct_marginal_20261201.csv), [current inference status](CURRENT_INTEGRATION_STATUS_20261201.md), [integrated scientific SI](V13_2_SUPPORTING_INFORMATION.md) |

Result 2 is a **main-text biological result**, using the author-adopted 9 December regional specification: 1° primary support and 5° coarse-support sensitivity, same historical within-pair-centred estimator, conditional pointwise intervals propagated from taxon/known-section and within-taxon Matérn covariance. All 30 original coefficients and bootstrap intervals are retained. The radiation–angle interval excludes zero only at 1°; historical Holm30 = 0/30 and the geographic-block rain–angle intervals include zero. The two grains are not independent replications and their taxon rosters differ. The protection–presentation hypothesis is not a tested fitness trade-off; image-plane angle is not validated gravity-referenced posture, chroma is not calibrated pigment concentration, and BIO15 is not drought intensity. [Final R2 lock](../../analysis/v5/V143_R2_FINAL_WORKFLOW_LOCK_20261209_JA.md). The original December 2 archive and R3/R4 remain unchanged; R1 follows its separately adopted reporting module. The Word manuscript is maintained separately.

R1 uses all 242 taxa for the observed-variance partition and whole-range comparison; the regional comparison requires sufficient neighborhood support (78 taxa). The earlier 1°/5° median-distance analyses and PR209 are supplemental, not replacements for the distinct adopted estimands. No hierarchy effect difference, global phylogenetic independence or historical convergence is established. PR210 preserves the qualitative full-cohort pattern after outline omission; sparse-roster uncertainty is wider.

## Cohort and period

Part I source 157,822 screened native records / 242 taxon names; R1 among 29,161 taxon pairs and within 78 taxa / 103,962 regional pairs; R2 eligible 63 taxa and 7,117 taxon-cells at 1°, 31 taxa and 814 taxon-cells at 5°. Part II 144,178 deduplicated complete-climate records, 79,421 complete-three-trait records. Cohorts overlap. Reported observation years 1899–2026, median 2023, 5th–95th percentile 2018–2026; metadata years, not authenticated historical capture dates. Climate normals 1981–2010. [Observation-year audit](SUBMISSION_OBSERVATION_YEAR_RESULTS_20261201.md).

## Reproduction status checked 2026-12-02

Scientific reference commit: `00f0c29b1d8496701ad6168cfa6e130fdaeb0efb`.
Reproduction branch before this crosswalk: `813bea0eccf9ef8f8f275a0c49ec657d2ef41450`.

[Authenticated-input archive/replay run 46831457051](https://github.com/zuizui0223/azami/actions/runs/46831457051): job metadata verifies **part1, marginal, hypervolume, curves all completed successfully**, including comparisons with the frozen results and sealing steps. The following four encrypted Actions artifacts exist and are not expired at this checkpoint. The final archive job in that run failed; its receipt was skipped. This historical failure was subsequently repaired; see the verified durable author-only archive checkpoint below.

| Replay component | Scope | Encrypted artifact |
|---|---|---:|
| Part I | Original seven tables (240 rows), original rarefaction, permutations, taxon bootstrap and collinearity | 15580092824 |
| Part II marginal | Four direct marginal endpoints | 15580871890 |
| Part II hypervolume | Four original primary point-estimate comparisons; archived 796 bootstrap draws are a separate audit, not a fresh bootstrap replay here | 15580247850 |
| Part II curves | Frozen conditional fits, distinct estimands and archived uncertainty | 15580117811 |

See `analysis/v5/v143_part1_replay_audit.py`, `v143_part2_marginal_replay.py`, `v143_hv_replay_audit.py`, `v143_curve_replay.py`. The initial archive failure and repair script are preserved. The subsequent repair and receipt have now been verified. Successful processed-input replay does not independently validate biological measurement accuracy, the original image labels, geographic sampling, climate extraction, all hypervolume bootstraps, or licensing.

## Author-only archive and licence census checkpoint (2026-12-02)

- [Repair run 46834832283](https://github.com/zuizui0223/azami/actions/runs/46834832283), job 143300598484, succeeded. The run logged `All five remote assets matched. Draft status confirmed.` Downloaded receipt artifact 15581857370: SHA-256 `9876bdbae5eaf245921e9ab005fe39ea15151b5cf9aae4b9407bfa84e1dc3f25`, verified against the artifact metadata; ZIP CRC checks passed. Its status is `PRIVATE_DRAFT_CIPHERTEXT_VERIFIED`; all four bundles report `AUTHENTICATED_ROUNDTRIP_VERIFIED` and publication approval false. The five asset IDs, names, byte sizes and SHA-256 digests in this receipt match current GitHub release metadata. Draft=true, published_at=null, all five assets uploaded. This verifies durable author-only GitHub storage beyond the transient Actions artifacts, not public or reviewer-accessible archival release. No encryption key, unapproved original record, manuscript binary, or archive download link is disclosed here. Independent decryption/key custody and repository continuity remain separate from the verified storage step.
- [Licence census run 46814429537](https://github.com/zuizui0223/azami/actions/runs/46814429537), job 143232391836, succeeded. Downloaded count-only artifact 15572921015: SHA-256 `ad7c647a053aa081e82a2ee9ecce1e1465b9a8e12fd65d1034ce2796e1f8e8f1` verified against metadata; ZIP CRC checks passed. All licence columns and photo attribution column were present in the authenticated historical source metadata. Aggregate counts only:

| Census cohort | Unit | Total | CC0 + CC BY | CC BY-NC | Missing/unspecified | Other recorded CC variants |
|---|---|---:|---:|---:|---:|---:|
| Full source | Observation | 665115 | 98342 | 416259 | 138247 | 12267 |
| Full source | Photo | 1122854 | 142189 | 711725 | 236681 | 32259 |
| Native before trait screen | Observation | 313350 | 49987 | 199993 | 58443 | 4927 |
| Native before trait screen | Photo | 534186 | 73790 | 345414 | 101824 | 13158 |
| Focal before observer deduplication | Observation | 297622 | 49301 | 185613 | 57494 | 5214 |
| Focal before observer deduplication | Photo | 466629 | 63093 | 298350 | 91822 | 13364 |
| Focal after observer deduplication | Observation | 144178 | 11078 | 91968 | 39460 | 1672 |
| Focal after observer deduplication | Photo | 224130 | 16872 | 143031 | 60114 | 4113 |

The rows sum to their respective cohort totals; the cohorts overlap and must not be summed. This census describes historical source and pre-trait-screen licence strings, not present-day permission or the final trait cohorts. Separate observation and photo rights; attribution present does not grant redistribution rights; missing/unspecified is not cleared. Recorded CC variants are not blanket permission for every planned use. No release authorization follows from these counts. Keep all record-level and processed row-level inputs in the author-only archive pending a defensible rights determination and approved access route. Do not alter the frozen analyses or samples merely to enable public release. A separate public candidate package, if proposed, must distinguish aggregate/code evidence, rights-cleared source materials, derived measurements and restricted content, and document any resulting coverage differences without replacing the manuscript results.

## Aggregate-evidence review candidate (2026-12-02)

- Built an aggregate-only candidate from [the explicit source allowlist](v143_review_candidate/source_allowlist.json), [builder](v143_review_candidate/build_candidate.py), [standalone verifier](v143_review_candidate/verify.py), and [scope statement](v143_review_candidate/CANDIDATE_README.txt). The source files are pinned to exact Git blob hashes and the previously verified conditional-curve aggregate artifact is pinned to its SHA-256.
- [Candidate build run 46891978187](https://github.com/zuizui0223/azami/actions/runs/46891978187), job 143498224163, succeeded. Artifact 15610625405 has SHA-256 `bb89879ab514ec1de03e3c67ca756c9de4430763e2c4250debe62264f68f8d1e`. Downloaded artifact and nested ZIP passed CRC and hash checks; the standalone standard-library verifier was independently executed locally and its result matched the author provenance receipt.
- The candidate `V14_3_aggregate_evidence_candidate.zip` (117,588 bytes, SHA-256 `20108e744a0cb83e90e7eaf5cee38474d911f2396d9eee0857264dae0fa8bcb8`) contains 19 aggregate tables / 1,751 rows, a manifest, README and verifier. Verified Holm arithmetic, four focal pointwise Result 2 contrasts and retention of all 30 primary coefficients, hypervolume thresholds, marginal arithmetic, 1,414 fitted curve values, and cohort/date totals. This is **AGGREGATE_CONSISTENCY_VERIFIED**, not a full statistical refit or biological measurement validation. The author provenance receipt is separate from the ZIP.
- No source records, images, precise locations, processed input matrices, keys, or manuscript binaries were included; no new licence or deposit authorized. Removal of direct author links is not a guarantee of double-anonymous review. This is not the entire supporting-information inventory or a reviewer-access solution. Retain the downloaded candidate and receipt outside the expiring Actions artifacts; future rebuilding requires the pinned conditional-curve aggregate bytes, recoverable through the established author-only analysis workflow if that artifact expires. No scientific results changed.

## Submission / publication gates

- The repository is public; do not upload the author-only manuscript, full working bundle, raw or row-level processed data, encryption keys, or unapproved reviewer-access material here. This crosswalk contains aggregate numbers already in the repository, not unpublished record-level inputs.
- V14.3 Word and integrated SI remain author working documents; only the numerical / manuscript-section crosswalk is synchronized here. Actual binary/SI layout, exact caption version and full package have not been copied or audited in this checkpoint.
- Preserve the original failed archive job and the repair path. The author-only archive storage gate is verified; keep public redistribution rights and anonymized durable reviewer access explicitly pending. Do not publish an existing draft or submit to a journal without author approval.
- See [GEB submission preflight](GEB_SUBMISSION_PREFLIGHT_20261201.md). Result 2's main-text priority is a manuscript organization decision, not evidence of a new significance test.

