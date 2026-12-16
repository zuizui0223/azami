# R4 · Is nearby chroma similarity concentrated below 100 m?

[Public run](https://github.com/zuizui0223/azami/actions/runs/49741350965) · [Code](https://github.com/zuizui0223/azami/blob/8263e33f579186630a467f093ff4f5c691b54a2d/analysis/v5/part2_r4_chroma_micro.py) · [Methods in Japanese](Methods.md)

In introduced *Cirsium vulgare*, the mean squared chroma difference below 1 km was 96.21% of that at 10–<100 km when partners were observed in a different year from the focal observation. Restricting the near band to 100–<1,000 m raised this ratio to 99.48%. We separated three changes in a fixed order.

| Comparison | Focal observations | Summed partner dates | Ratio |
|---|---:|---:|---:|
| Original | 3,896 | 6,478 | 96.21% |
| Retain focal observations eligible after exclusion | 3,521 | 6,056 | 98.54% |
| Also retain only eligible partner dates | 3,521 | 5,578 | 99.41% |
| Exclude partners below 100 m | 3,521 | 5,578 | 99.48% |

The 375 focal observations lost after exclusion had a ratio of 74.67%. Changes in eligible focal observations and dates accounted for most of the shift. The last step changed the ratio by 0.07 percentage points. This descriptive partition depends on the order of restrictions.

## Direct comparison

Partners in the two local bands shared a calendar date within seven days of the focal month and day. They were observed in a different year from the focal record and by observers other than the focal observer. This comparison does not require a regional partner.

| Introduced species | Focal observations | Below 100 m relative to 100–<1,000 m | Range after omitting focal blocks |
|---|---:|---:|---:|
| *C. vulgare* | 354 | 100.6% | 95.5–105.9% |
| *C. arvense* | 588 | 87.3% | 82.1–93.3% |

For *C. vulgare*, excluding coincident coordinates gave 97.1%, and restricting reported positional uncertainty to 30 m or less gave 96.4%. Both omission ranges crossed 100%. For *C. arvense*, requiring partners in all three bands reduced the sample to 252 focal observations and gave 95.4% (90.1–102.9% across omissions). Restricting positional uncertainty separately gave 52.9% for 312 focal observations. Sample composition changed with each restriction. These exploratory comparisons offer no common 100 m threshold. Photographs are not individually marked plants.

[All contrasts](micro.csv) · [Sequential changes](steps.csv). In the direct rows far_msd denotes 100–<1,000 m. In the sequential rows it denotes 10–<100 km. Four of 144 combinations lacked support. Omission ranges are sensitivity checks, not confidence intervals.
