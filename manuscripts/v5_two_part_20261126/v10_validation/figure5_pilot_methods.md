# Figure 5 photographic tissue audit

## Sampling and replay

The sampling unit was a matched *Cirsium vulgare* observation. For each of the two sides of each Figure 5 panel, we divided eligible records at the native-reference 30th and 70th percentiles of photographic chroma (C* = 22.1133 and 37.3775). Values equal to a cut entered the upper interval. We drew one observation uniformly from each of the 12 strata using NumPy's default random-number generator with seed 20261129, after sorting on observation identifier. All 12 draws referred to distinct observations. We included every head contributing a finite, usable chroma value in those observations, including heads that would later prove visually unassessable. An independent permutation with seed 941743 assigned blinded head labels. Group, colour stratum, observation and photo identifiers, automated masks and per-head values were hidden in the review sheets.

All 24 original medium-size image URLs yielded JPEGs. We recreated the archived 12%-per-side padded detector crops and their JPEG encoding. The source routine estimated per-head C* using both the original image and its horizontal reflection. All 56 recovered head values matched the frozen measurements to a maximum absolute difference of 7.11 × 10⁻¹⁵ C* units. The maximum difference across 12 observation medians was 3.55 × 10⁻¹⁵. The archive had no source-image hashes against which to verify historical byte identity.

## Tissue annotation and scoring

Two AI-assisted reading sessions reviewed disjoint, randomly ordered halves of the 56 crops. Readers used image anatomy to outline two separated interior patches of visually identifiable corolla tissue on one target head. An image without two attributable patches was retained with its reason for failure. Reviewers saw the native pixel dimensions and an overlaid coordinate grid. Polygon vertices in the 0–100 coordinate system were mapped to the nearest native pixel using the width or height minus one. Labels and polygons were fixed before linking them to numerical outcomes. Each pixel in the polygon union contributed once. Scoring used the archived 8-bit OpenCV Lab transformation and float32 square-root calculation. The head statistic was the median pixel C*. The observation statistic was the median across heads. A sensitivity check eroded each manual mask twice with a 3 × 3 square.

| Group | Sampled observations | Sampled heads | Heads with two patches | All heads assessable | Some heads assessable | No head assessable |
|---|---:|---:|---:|---:|---:|---:|
| 5a native | 3 | 14 | 5 | 0 | 3 | 0 |
| 5a introduced | 3 | 21 | 11 | 0 | 3 | 0 |
| 5b analogous | 3 | 9 | 4 | 0 | 2 | 1 |
| 5b novel | 3 | 12 | 4 | 1 | 1 | 1 |
| Total | 12 | 56 | 24 | 1 | 9 | 2 |

Of the 32 unassessable crops, ten showed pappus, nine showed closed or senescent heads or bracts, seven had indeterminate or truncated targets, and six had insufficient spatial detail. Of the two unassessable observations, one showed only closed, senescent or pappus-bearing heads. In the other, the images did not establish whether measurable corolla was present. The two readers scored 17/28 and 7/28 heads as assessable in their respective halves. No head was assigned twice, so these counts cannot distinguish image composition from differences in reader judgement.

## Interpretation

Across the 24 assessable heads, manual minus automated C* had a median of +7.34 and the median absolute difference was 8.07. Two-pixel erosion left pixels in every assessable head and changed manual C* by a median absolute 0.58. The original automated mask contained 22,313 of the 23,063 marked interior pixels. The median per-head capture fraction was 100% (interquartile range 98.05–100%). Capture quantifies inclusion of marked interior tissue. Tissue identity across pixels outside the manual patches remains unknown.

Across the ten observations with at least one assessable head, the median of the manual-minus-automated observation differences was +9.58 C* when both measurements used the same assessable heads. Comparing the manual median with the original all-head median yielded +30.15 C*. For the nine partial observations this comparison combines a change of mask with a change of contributing heads. The only fully assessable observation differed by +6.28 C*. Each stratum contributed only one observation and selection was stratified on the original outcome. Descriptive rates and differences apply to the sample. Neither panel had complete observations on both sides, and the data do not support a population-level tissue-bias correction.

A related independent field-image study documented unopened buds, fruits and neighbouring plants among sources of erroneous flower presence calls. Dinnage et al. (2025), *Methods in Ecology and Evolution*, https://doi.org/10.1111/2041-210X.70081 (Figure 5). The present audit additionally assessed whether the image exposed sufficiently resolved tissue inside an individual thistle head for chroma measurement.
