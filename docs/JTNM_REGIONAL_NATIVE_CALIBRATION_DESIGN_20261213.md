# JTNM regional native calibration (2026-12-13)

## Empirical checkpoint (aggregate only)

Reopened actual PR218 A artifact 16363638749 (SHA256 ccac0c789d45929a450bc61c9acae19c936fd1442e47b3db16981947a3472e0f) and PR288 regional artifact 16612470778 (SHA256 7fcf0512446a2e27c943e8bfd0290c89a0ae40b876c04647a61e1c6864c3adf4). All member CRCs pass. Exact 201-region roster, 402 quadrature rows, common trait mass, support arithmetic and both quadrature replicates replayed. Executed local audit twice; all output tables byte-identical.

Using the original full observer-weighted annual-PC3 marginal climate TV dE, define R_lo=s*R_supported and R_hi=R_lo+(1-s), with s the fraction of sampled common-trait quadrature nodes at which conditional climate TV was supported. These are bounds for the actual sampled quadrature-node average only, NOT integration or ecological sampling confidence intervals. Average the two quadrature replicates per region; subtract dE. Do not conflate these with the earlier whole-range JTNM numerical intervals.

| Species | Comparison | Regions | Mean sampled supported fraction | Both replicates fully supported | Positive lower | Negative upper | Unresolved | Mean lower | Mean upper |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|
| CA | introduced vs native | 50 | .588125 | 2 | 2 | 0 | 48 | -.369662 | .042213 |
| CA | native leave-region-out | 40 | .581250 | 1 | 0 | 1 | 39 | -.346550 | .072200 |
| CV | introduced vs native | 74 | .463682 | 1 | 1 | 0 | 73 | -.479892 | .056425 |
| CV | native leave-region-out | 37 | .501689 | 1 | 1 | 0 | 36 | -.376588 | .121723 |

Reopened actual regional rank-first artifact 16490130116 (SHA256 98b387377f4294ccf0513053c9dd0ad57fd54b8ceca3585fe6f2f7abc0103541). Applied existing 223 all_common pairs (both matching rules, all scopes), not rematched on outcomes. Pair contrast bounds (introduced minus native reverse excess) include zero in all 223. Pair roster was matched on BIO15 climate overlap and optionally record count; using it for annual-PC3 is a fixed cross-domain sensitivity, not matching PC3 itself. Repeated pairs across rules/scopes are not independent. No forward regional estimate is available in these aggregates. Therefore neither an invasion-specific reverse excess nor an invasion-specific reciprocal gap is established.

## Frozen next test

Use original S2 161089 observation roster and exact PR218 A TDWG3 depth16 eligibility and four original draw seeds. 124 introduced-vs-native comparisons, 77 native leave-one-region-out comparisons. Both arms use 16 independent observer IDs, 8 from each original observer half, one sampled observation per ID; no observer reuse across arms. Preserve native full-cohort scales, native annual PCA basis, original product-kernel lattice step .25, bandwidth .5, finite Gaussian truncate 4. Raw observation distributions only, no availability reweighting in this depth calibration. No imposed trait direction or additional predictors.

For each draw, evaluate both joint conditionals for BIO15 x trait3 (exact streaming) and annual PC3 x trait3 (32768 fixed joint mixture MC draws, vectorized exact point evaluation). Same original JTNM method, no regression. Record alphaE/alphaT, both marginal TVs, both normalized conditional TVs and pooled matched TVs, marginal-baseline excesses, cancellation, and excess gap. Undefined common support or memory/numerical failure retained, never zero-imputed. PC3 simultaneous Hoeffding error across all 804 draws x 3 joint integrals; constrain only by known deterministic inequalities. These are numerical intervals, not biological sampling error. Replay PR218 depth16 mean/min/max marginal TVs on all completed marginal cases. Confirm original 201 region counts and 4 draws. Report all cases, then aggregate only regions with all four completed draws; use fixed 223 prior pairs separately per domain, with unmatched/unsupported pairs explicit. Full-depth region estimates and geography-standardized core/exterior comparisons are distinct estimands, not implied by this test. This is a descriptive finite-depth calibration, not evidence of independent invasions, trait causality, genetic adaptation, physiological tolerance or invasive advantage.

Existing authorized source restoration only. No protected row export. Main, Part I, PR298 and manuscript remain unchanged. Empirical output pending until actual runner artifact verified.
