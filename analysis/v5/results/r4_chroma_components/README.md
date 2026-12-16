# R4 · How much corolla chroma variation occurs within the same grid cell and calendar month?

This exploratory comparison covers photographic observations of introduced *Cirsium vulgare*. Both climate groups are in the introduced range. The native reference consists of 30,560 observations. The inner group falls within the region containing 95% of estimated native climate density, and the outer group represents climates uncommon in the native records. The primary comparison uses observation weighting and allows fractional membership near the boundary.

| Region | Cell | Observations | Cell–month strata | Within-stratum share, inner | Within-stratum share, outer | Total variance contrast |
|---|---:|---:|---:|---:|---:|---:|
| Southern Africa | 1° | 867 | 51 | 90.4% | 90.0% | −2.81% |
| Southern Africa | 5° | 1,719 | 39 | 93.9% | 93.6% | −11.28% |
| North America | 5° | 34,367 | 247 | 89.6% | 88.8% | +0.36% |

The inner and outer groups have the same cell–month composition in each row. The 1° comparison in North America had insufficient overlap. The two southern African rows use different observations. On the **same 867 observations**, tightening geographic matching from 5° to 1° while preserving the parent cell–month weights changed the contrast from −7.08% to −2.81%. At 1°, variance was smaller in the outer group in 25 of 51 strata and larger in 26. Removing one 5° block at a time reversed the sign of the final estimate once in five trials.

## Reading the aggregate table

[summary.csv](summary.csv) contains 32 settings including 12 without sufficient support. Blank estimates indicate insufficient overlap. Settings reuse observations. S2 requires all three floral traits. The chroma sample relaxes this rule on the introduced side. The observer analysis balances observers before matching. The hard_grid analysis assigns each record to just one climate group.

- Empirical total variance is the sum of variance within cell–month strata, variance among monthly means within cells and variance among cell means. Each contribution ending in _pp is the outer minus inner difference divided by inner total variance and multiplied by 100. Contributions sum to variance_pct.
- The cross statistic averages half the squared chroma difference between observations by different observers within each cell–month stratum, then averages across strata. The pool statistic uses the same observations and weights across the whole matched sample without the stratum restriction. Their ratio, cross_fraction, is a separate diagnostic.
- A cell may contain many sites. Calendar months pool years. The measured dispersion includes floral variation, imaging conditions and extraction uncertainty. Neither individual plants nor establishment outcomes were tracked.

[Code at run commit](https://github.com/zuizui0223/azami/blob/445f79c3df24913b61c398b1431ee68ab0a69206/analysis/v5/part2_r4_chroma_components.py) · [Actions run](https://github.com/zuizui0223/azami/actions/runs/49687486738) · [Earlier matched analysis](https://github.com/zuizui0223/azami/actions/runs/49684649730)

The table joins support.csv to the matched_month rows of components.csv from artifact 16949247324, SHA-256 `2ab5bf15450a54d0c64020843ea0d9f3671eca549673403570382e077b38fc18`. The source observations remain protected.
