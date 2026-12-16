# R4 · How similar is corolla chroma in nearby observations?

Photographic records of two *Cirsium* species were compared within each species and range status. For each focal observation we compared chroma with observations from different observers in the same calendar year within seven days on either side. We required at least one partner at each distance. Each focal observation contributed one mean squared difference per distance band.

The table gives the ratio of the mean squared difference below 1 km to that at 10–<100 km. A ratio below 100% indicates smaller chroma differences at short distances. The last three columns use stricter matching and their own subsets.

| Species | Range | Focal records | Primary ratio | Same partner date | Disjoint records | Disjoint observers |
|---|---|---:|---:|---:|---:|---:|
| *Cirsium arvense* | native | 3,527 | 84.0% | 89.0% | 81.9% | 83.2% |
| *Cirsium arvense* | introduced | 4,566 | 89.8% | 95.3% | 93.0% | 97.3% |
| *Cirsium vulgare* | native | 1,400 | 86.7% | 93.5% | 88.0% | 85.3% |
| *Cirsium vulgare* | introduced | 4,156 | 79.2% | 80.9% | 82.1% | 81.5% |

## Main observation

Short-distance similarity was most consistent in introduced *C. vulgare*. For date-matched triplets without record reuse the median ratio was 82.1% (median 860 triplets per draw). It was 80.9% inside the native 95% climate region and 82.0% outside. In both climate subsets, the near mean squared difference was smaller in all 199 alternative matches. The two percentages use separate sets of records and do not establish equivalence.

When all three records required reported positional uncertainty above zero and at most 100 m, the median ratio was 78.9% for introduced *C. vulgare* and 99.0–100.7% for the other three groups. Eligible observations changed with the filter. Comparisons excluding all distances below 100 m or excluding same-day matches gave ratios of 86.5% and 89.6% for introduced *C. vulgare*. This pattern describes photographic observations in the sampled areas. It does not identify individual plants or the mechanism of similarity.

## What the controls measure

- **Same partner date.** Near and far observations share the exact calendar date, which can differ from the focal date by up to seven days. Eligible partner dates receive equal weight within each focal observation.
- **Disjoint records.** Each triplet consists of three distinct observers, with the two partners observed on the same date. A randomized greedy algorithm uses no record twice per species, range, setting and draw. The last column also excludes reuse of an observer across triplets in a draw. The reported values are median ratios over 199 matching orders. Their spread describes dependence on matching order. The draws reuse the underlying photographs.
- **Spatial and timing coverage.** All 161,089 three-trait records entered the initial census. Before matching, all 4,316,097 unordered pairs below 10 km were recovered across the four groups. The focal subset with both near and far coverage consisted of 13,649 records. Sampling is geographically uneven and nearby observations can depict the same plant or share conditions of observation.
- **Interpretation.** Nearby records had smaller average squared chroma differences in the main comparisons. The absolute differences were substantial at both distances. Neither this ratio nor changes between matching schemes identify genetic variation, plasticity or selection.

## Aggregate tables

[paired.csv](paired.csv) contains support and estimates from the primary run, with alternative weighting by focal observer and 1° cell. The near and far links are directed. The 5° omission check removes focal records while retaining the full partner pools. The 100 m exclusion removes all records closer than 100 m from the near arm. The accuracy filter requires reported positional uncertainty above zero and at most 100 m. The all_bands check adds a 1–<10 km partner requirement.

[triplets.csv](triplets.csv) reports the additional sensitivity analysis. The percentile columns describe alternate matches. The inner and outer settings in both tables require all observations to fall on the same side of the species-specific native 95% climate density region, using exclusive climate assignments. These are comparisons of spatial similarity within each climate subset. Sample composition and denominators differ across subsets. Blank or unreported estimates are unavailable.

[Primary run](https://github.com/zuizui0223/azami/actions/runs/49689917624) · [Triplet run](https://github.com/zuizui0223/azami/actions/runs/49690920424) · [Earlier pair census](https://github.com/zuizui0223/azami/actions/runs/49214184978)

Artifact 16950287918 at commit 44de0312d82b5cec5209a56925188042dc37cf9d has digest `sha256:f703f3d64eff16902d54d1ab77bedded63b17dd79fe71d69bb37ac7197e5188a`.

Artifact 16951172932 at commit 6b2ee1b296f425d38ae8e3916fe6d56956584fb8 has digest `sha256:0fa221dc835526174512f8e6f3210079c3d268d3c36a758fd637eb271826191a`.
