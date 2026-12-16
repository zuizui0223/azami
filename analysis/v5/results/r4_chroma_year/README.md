# R4 · Nearby chroma similarity across years

[GitHub Actions](https://github.com/zuizui0223/azami/actions/runs/49712041406) · [Analysis](https://github.com/zuizui0223/azami/blob/f2fc7a7df615fb24c972f8e4b96e22cc862a5304/analysis/v5/part2_r4_chroma_year.py)

For each focal record, partners within 1 km and at 10–<100 km shared an exact observation date within seven calendar days of the focal month and day. Each partner was recorded by someone other than the focal observer. Different focal records can reuse partners. We averaged squared chroma differences over partners, then dates, then focal records. The ratio divides the near mean by the regional mean. Across-year comparisons include earlier and later years.

## Results for introduced Cirsium vulgare

| Focal records | n | Near mean squared difference | Regional mean squared difference | Ratio |
|---|---:|---:|---:|---:|
| All eligible within year | 2,156 | 356.7 | 441.1 | 80.9% |
| All eligible across years | 3,896 | 401.8 | 417.7 | 96.2% |
| Shared focal records, within year | 882 | 390.5 | 431.4 | 90.5% |
| Shared focal records, across years | 882 | 385.3 | 470.3 | 81.9% |
| Eligible only across years | 3,014 | 406.7 | 402.3 | 101.1% |

The apparent difference between within-year and across-year similarity changed direction when the same focal observations were used. For those 882 focal records, the lower across-year ratio largely reflected greater regional differences. The short-distance mean changed little. In the full across-year sample, excluding distances below 100 m yielded a ratio of 99.5%. These comparisons are sensitive to observation coverage and distance. They cannot establish temporal change in individual plants or populations.

Within climates uncommon in the native range, across-year ratios were 93.1% in introduced C. vulgare and 101.0% in introduced C. arvense. The comparisons use different observations and do not establish a climate effect.

## Files

[year.csv](year.csv) contains all 50 summaries. The same and other rows use all eligible focal records within and across years. The shared rows restrict both comparisons to identical focal records. The one and two_plus pair of shared rows applies the same restriction to one-year and longer gaps. In [complement.csv](complement.csv), exclusive subsets were derived from count-weighted differences of the full and shared sums before taking ratios. Precision and distance exclusions were applied separately to the full across-year comparison. [Methods.md](Methods.md) gives the definitions in Japanese.
