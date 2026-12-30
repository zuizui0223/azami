## Fixed-cohort precipitation comparison

[Successful run 52689551037](https://github.com/zuizui0223/azami/actions/runs/52689551037) at d9326bd1725c22dcf69f212637a13cae09f21cec. All 15 annual inferences reproduced. All 24 monthly rasters matched historical hashes. No missing dates or locations. This is an exploratory comparison, separate from the manuscript.

| Rain window | Rain–angle | Radiation–angle | Seasonality–chroma |
|---|---:|---:|---:|
| Annual | .04233 | .01860 | .000745 |
| Warmest quarter | .08069 | .02300 | .000828 |
| Months ≥5 °C | .37789 | .01338 | .001006 |
| Photo month | .14629 | .02378 | .001392 |
| Three prior months | .16115 | .01075 | .001308 |

Two-sided pointwise P values. In all.csv and focal.csv, annual_rain labels the replaced predictor slot. Read it together with window (annual, warmest3, growing5, photo, prior3, respectively). Five observations had no qualifying month and were assigned a growing-season sum of zero. Correlations are unweighted across the 7,112 taxon cells. All alternative fits converged. One covariance parameter reached a bound for outline throughout and for angle in warmest3 and prior3.

Only seasonality–chroma survives Holm adjustment within every specification and across the 15 focal comparisons. None survives a single Holm family of 75. No additional association reached pointwise P < .05. Chroma showed no clear association with rain amount in any window. The data do not establish a pre-flowering pigment mechanism or distinguish slopes across dependent windows. Retain the annual reference.
