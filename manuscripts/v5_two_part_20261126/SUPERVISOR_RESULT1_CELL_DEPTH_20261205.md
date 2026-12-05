# Result 1 — cell sampling depth sensitivity (2026-12-05)

The original design uses eight cells per taxon in each of 24 draws to equalize cell sampling, but neither the historical implementation nor the aligned analysis establishes eight as an adequate sample size. This audit is requested specifically to check sampling depth, not to select a significant result. Freeze the 63/31 original taxon rosters, all cell medians, taxon-equal standardization, dominant sectors, five climate axes, three trait axes, threshold, eligibility rules and aligned estimand/geo model. No new observation, threshold, trait, geography specification or preferred grain.

## Design

- Report cell-count quantiles and number of original taxa with at least 8, 16, 32 and 64 cells, plus the distinct-cell fraction actually used across the original 24 draws. Counts only, no names or coordinates.
- Reproduce the original eight-cell draws exactly (seed 20261109) and verify the aligned observed and adjusted effects against run 47478507931. Extend each draw with a separate fixed RNG (20261205), sampling unused cells without replacement to min(16,n) and min(32,n). Thus larger caps are nested within a draw and **no original taxon is dropped because of its cell count**. Twenty-four draws per cap; exact full-cell analysis without random draws as the final endpoint. The full analysis uses all available cells in the original eligible roster, not all raw photographs.
- Within a taxon use unordered distinct-cell pairs; between original distinct dominant sectors use all cross-cell combinations. Preserve the original climate-only eligibility gates (within >=2 analogue pairs and >=1 nonanalogue; cross >=3 analogue pairs with >=2 endpoints per side; >=40 qualified cross groups and >=2 sector-pair types per draw). The eligible group roster may change when more cells are used; report group/taxon support and distinguish this sensitivity from holding group eligibility fixed. Do not relax failed gates.
- Use original equal-group within-draw means and the inverse-analogue fraction weighting for the aligned partial regression, with fixed L=log(1+km/100), L². Compute original-scale T0 and T_adj, with both algebraic identities verified. For each cap report actual cell totals and distinct-cell coverage, group/pair counts and support. No pair rows treated as independent observations.
- Same 3999 whole-taxon bootstrap replicates (cross weights multiplicity product). Normalize within each draw, equal draw weights; require >=95% valid replicates, >=10 informative taxa/groups, condition index <1e6. Report pointwise 95% intervals and paired changes against eight on the same bootstrap indices, recognizing that the comparison roster can differ. The 12 new adjusted endpoints (16/32/all × two grains × two scopes) also have a fixed Bonferroni 99.5833% percentile interval family. The original four 98.75% intervals and original permutation Holm families remain untouched. Sensitivity not a new independent confirmation; no additional permutations or selection among depths by P/CI.
- Full-cell estimates are computed in bounded-memory row chunks; verify against direct moments in synthetic within/cross cases. No extra confirmatory claim from sensitivity, no new model search, no raw observations, coordinates, taxon identities or cell-level arrays exported. Main branch, Result 2 and Part II remain unchanged. Poster reporting should describe eight as an equal-effort subsampling choice, not an optimal or sufficient sample size; if sensitivity unstable, explicitly disclose and revisit target estimand rather than choose the most positive cap.


## Completed sensitivity — 2026-12-05

[Run 47479781068](https://github.com/zuizui0223/azami/actions/runs/47479781068), job 145547724996, succeeded; [aggregate artifact 15914544693](https://github.com/zuizui0223/azami/actions/runs/47479781068/artifacts/15914544693), verified SHA-256 `f93715b93ac2b67e56179d3a64b5b14773b30d3d98fcf538391b625c3a966993` and ZIP integrity. Original eight-cell estimates and intervals reproduced; all 3999 bootstraps valid for all 16 endpoints. Both original-scale identities independently verified from aggregate output.

| Grain | Original taxa | Available taxon-cells | Median cells/taxon | Taxa with >=16 | Taxa with >=32 | Unique cells used at 8 x 24 draws |
|---|---:|---:|---:|---:|---:|---:|
| 1° | 63 | 7117 | 40 | 52 | 39 | 3472 (48.78%) |
| 5° | 31 | 814 | 15 | 15 | 5 | 743 (91.28%) |

| Grain | Scope | 8 | Cap 16 | Cap 32 | All | All-cell 99.5833% interval |
|---|---|---:|---:|---:|---:|---|
| 1° | within | .027800 | .022942 | .023657 | .021043 | [-.042443,.080303] |
| 1° | cross | .034710 | -.015430 | -.062218 | -.058729 | [-.211991,.084809] |
| 5° | within | .159606 | .186869 | .188845 | .184826 | [.048917,.345674] |
| 5° | cross | .044174 | .043255 | .019779 | .027482 | [-.331748,.286441] |

The three new positive adjusted intervals are all 5° within-taxon: cap16 [.052993,.341676], cap32 [.049690,.350916], all [.048917,.345674]. The 5° within-taxon informative roster remains 30; the larger caps use fewer than their nominal maximum in many taxa (mean 13.23/17.68 at caps16/32). This establishes robustness of the original positive qualitative conclusion to the tested cell depth choices, not optimality of eight cells or independent confirmation. The 1° cross-taxon point estimate changes sign and eligible groups expand (296→469), so the quantitative cross-taxon contrast is sensitive to cell depth. No direct scale/scope differences tested. Keep the original result and all sensitivity estimates; no choice of depth by significance. V14.18 poster incorporates aligned original-scale panel and 5° depth sensitivity; Part II unchanged.
