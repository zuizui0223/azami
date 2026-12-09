# Spatial-grain support audit — verified result (2026-12-09 JST)

[Actions 48272228539](https://github.com/zuizui0223/azami/actions/runs/48272228539), job 148192811195: SUCCESS. The report job also succeeded; historical climate_fit was skipped. Artifact 16266274457 (2,267 bytes), SHA-256 424063c3d32cdd846732a6e160f1852ca9fec29e896745c2538bcbf340a956fd independently matched the downloaded ZIP. CRC passed for all three members; 8 support rows, 40 climate-axis rows, RMS arithmetic and singleton fractions checked from the full-precision aggregate. Adjacent CSVs are log-precision copies. No ecological regression, resampling, or new test.

## Empirical support

| Angular grain | Eligible taxa | Cells | Records | Median records/cell | Singleton cells (%) | Climate RMS | Common-31 climate RMS |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 0.5° | 70 | 15,252 | 155,053 | 3 | 32.763 | .114311 | .084797 |
| 1° | 63 | 7,117 | 153,843 | 5 | 22.720 | .138547 | .113368 |
| 2° | 53 | 2,987 | 151,104 | 9 | 16.137 | .176220 | .154818 |
| 5° | 31 | 814 | 132,998 | 20.5 | 11.057 | .204438 | .204438 |

1° retains 90.0% of 0.5° eligible taxa and 99.22% of its records, while reducing singleton frequency by 10.04 percentage points. Compared with 1°, 5° retains 49.2% of taxa and 86.45% of records; its cell median count increases 4.1-fold. The common roster is 31 taxa and exactly 132,998 observations at all grains. Within this fixed cohort, climate RMS increases at each coarser grain; excluding singleton cells also gives .107304, .132987, .168947, .215147. Common-cohort precipitation RMS increases .083818 → .117457 → .165251 → .206652, and precipitation seasonality RMS .059664 → .099402 → .158374 → .214052. These are observed-climate representation errors, not trait-measurement errors or ecological effect estimates.

## Decision

Retain historical 1° as finer primary display and 5° as coarse-support sensitivity. Swenson et al. (2012), GEB 21:798–808, doi:10.1111/j.1466-8238.2011.00727.x, Methods pp.800–801, explicitly used both grains and a coarse-grain sensitivity to assess sampling heterogeneity. This is a precedent, not evidence that either is uniquely optimal for Cirsium. The audit was conducted after the historical results were known but did not use phenotype values after the joint QC screen. It documents an interpretable tradeoff; all four grains trade off taxon coverage, replication and climate heterogeneity. No composite score, new cutoffs, or 0.5°/2° trait models. The original 1°/5° regression cohorts and all 30 estimates/intervals remain unchanged. Fixed angular support varies in area with latitude. The existing regional associations are exploratory (historical Holm30 non-support and rain–angle geographic-block sensitivity retained); this audit does not establish robustness to all scale or sampling choices. Stop the scale search.
