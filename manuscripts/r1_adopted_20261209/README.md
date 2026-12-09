# Adopted R1 — 9 December 2026

Controlling R1 reporting module: [Introduction, Methods, Results and Discussion](R1_TEXT.md), [Figure 2](FIGURE_2_R1.svg), [figure values](figure2_data.csv), [supplementary evidence](R1_SUPPLEMENT.md).

Adopted: equal-taxon variance partition, PR205 whole-range dyadic model and PR206 within-taxon regional model. The paper supplement focuses on outline omission, sparse taxon sampling and geographic record deletion. HDR and limited phylogeny are summarized; PR209 and other exploratory comparisons are preserved in [history](R1_EXPLORATORY_HISTORY.md). All PR210 results and incomplete intervals remain archived. No new primary model or result. R2–R4 and private Word/SI remain unchanged.

[Workflow lock](../../analysis/v5/R1_ADOPTED_WORKFLOW_LOCK_20261209_JA.md). Routine verification: python -m analysis.v5.r1_adopted_report --check. Optional protected replay defaults to the five relevant density-overlap fits (two main results and three sensitivity fits), plus the original variance partition. Geographic deletion is verified from frozen results. A separate archive scope replays all twelve original PR210 models. Both use pinned original analysis functions; focused replay applies a small execution-only row-selection patch in the temporary checkout. No reference values are overwritten.
