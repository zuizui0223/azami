# R2 sensitivity to the cell sampling seed

[Run 52456547358](https://github.com/zuizui0223/azami/actions/runs/52456547358) · [Driver](../seed_sensitivity.py) · [All 15 relationships](summary.csv) · [Joint counts](joint.json)

This analysis starts from [main bbb6d406](https://github.com/zuizui0223/azami/commit/bbb6d40668983326e26b5bc66404ef82ef78b5fa). It uses the original angle and chroma and the geometrically corrected legacy outline. The fixed panel contains 153,527 observations in 7,112 taxon–cells from 63 taxa. Each schedule draws eight cells without replacement per taxon in each of 24 draws. Only the cell sampling seed changes. Seeds 1–1000 enter the summaries. The archived seed 20261109 is used separately to check the 15 estimates, standard errors and p-values against the locked tables.

The taxon and section effects, spatial model and ordering seeds are held fixed. The same fitted covariance per trait is propagated through each schedule's own projection. Batched variances are checked against the production covariance on the first schedule of every batch. Each schedule has 15 two-sided conditional tests at 0.05 and a separate Holm adjustment over those 15 tests.

Pattern positions are annual precipitation → angle (+), radiation → angle (−), precipitation seasonality → chroma (+). A one requires both the specified sign and significance. The “only3” count additionally requires no significant result in the remaining twelve. Other associations count in either direction. The coefficient quantiles describe variation across sampling seeds on the same data. They are not confidence limits for population slopes. No schedule replaces the original.

## Results

All schedules had 24 qualifying draws. All three directions agreed with the original in 1,000/1,000 schedules. All three met nominal significance in 72 schedules, with no additional nominal associations in 63 of those. At least one other association met nominal significance in 83 schedules. No schedule retained all three after Holm adjustment.

| Trait | Climate | Original β | Median β | Same sign | Nominal p < .05 | Holm p < .05 |
|---|---|---:|---:|---:|---:|---:|
| angle | annual rain | 0.1163 | 0.0949 | 1000 | 185 | 0 |
| angle | mean temperature | -0.1067 | -0.0407 | 866 | 0 | 0 |
| angle | precipitation seasonality | -0.0474 | -0.0134 | 680 | 0 | 0 |
| angle | radiation | -0.1839 | -0.1500 | 1000 | 357 | 4 |
| angle | temperature seasonality | -0.0746 | -0.0428 | 900 | 3 | 0 |
| chroma | annual rain | 0.0314 | 0.0289 | 957 | 0 | 0 |
| chroma | mean temperature | -0.0448 | -0.0247 | 797 | 0 | 0 |
| chroma | precipitation seasonality | 0.2013 | 0.1871 | 1000 | 995 | 646 |
| chroma | radiation | -0.0954 | -0.0760 | 994 | 4 | 0 |
| chroma | temperature seasonality | 0.1291 | 0.0921 | 996 | 76 | 1 |
| outline | annual rain | 0.0326 | 0.0108 | 684 | 0 | 0 |
| outline | mean temperature | 0.0303 | 0.0305 | 783 | 1 | 0 |
| outline | precipitation seasonality | 0.0446 | 0.0408 | 961 | 0 | 0 |
| outline | radiation | -0.0282 | -0.0192 | 715 | 0 | 0 |
| outline | temperature seasonality | 0.0374 | 0.0448 | 901 | 1 | 0 |

Counts are out of 1,000. The nominal and Holm columns count either direction. All 15,000 coefficients plus the 15 reference values and per-seed joint counts are in [the run artifact](https://github.com/zuizui0223/azami/actions/runs/52456547358/artifacts/18116394255) subject to Actions retention. Tables in this directory were transcribed from the aggregate job log and checked for agreement of joint and marginal counts.
