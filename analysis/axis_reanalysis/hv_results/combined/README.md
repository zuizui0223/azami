# Figure 5 | Native trait space and regional rarity

[Vector PDF](Fig5.pdf) · [PNG](Fig5.png) · [Volume estimates](../volume_summary.csv) · [Regional tests](../rarity/README.md)

![Figure 5](Fig5.png)

**Figure 5. Flower-head traits remain largely within native trait space across contrasting climates.** (a–d) Circle areas represent 95% highest-density regions for annual climate (five variables) and flower-head traits (angle, chroma and outline ratio). The introduced region (orange plus purple) has a fixed area in each diagram. Bold percentages give the fraction of that area shared with the native region (teal plus purple). Circle shapes and positions are schematic. KDE overlap gives shared probability mass. (e, f) Each 1° introduced cell was scored for the rarity of its median climate and trait combinations relative to native cells. Both axes show deviations from the mean rank in each 20° region, in percentile points. Positive values indicate greater rarity. Pale dot area represents the number of cells per four-by-four percentile-point bin. Dark dots show means by climatic rarity decile. Lines use all contributing cells. Shading shows pointwise 95% regional bootstrap intervals. Regional sign-flip tests of the correlation between centred ranks (ρ) use Holm correction across the two species. Sample sizes count cells.

## Reading the two scales

In *C. vulgare*, introduced cells with rarer climates tended to have rarer median trait combinations (ρ = 0.188, adjusted P = 0.002). The association was weaker and uncertain in *C. arvense* (ρ = 0.093, adjusted P = 0.252). The species difference was not tested. Neither species showed a significant association for individual observations or paired 95% boundary crossings. A rare combination can still lie within native trait space. This cross-sectional comparison does not establish that introduced populations evolved new traits.

## Reproduction

Run `python build.py` in this directory using numpy, pandas, scipy and matplotlib. No observation coordinates or photographs are required.

- [Volumes](https://github.com/zuizui0223/azami/actions/runs/52544986744) use 45,800 native and 40,479 introduced observations of *C. arvense* and 30,494 and 43,989 of *C. vulgare*. Each diagram scales volumes to the introduced volume before averaging integration replicates. Numerical quadrature checks the area of each intersection. Complete containment refers to the estimated 95% region on the fitted grid.
- [Rank summaries](https://github.com/zuizui0223/azami/actions/runs/52550992462) reproduce the [earlier paired analysis](https://github.com/zuizui0223/azami/actions/runs/52548248902). Continuous rarity is the average negative log density up to an additive constant over 32 native reference draws. The script ranks introduced cells across each species before subtracting regional mean ranks. Eligible blocks contain at least three cells with variation on both axes. The figure checks cell counts, regional counts, correlations and both P values against the archived main_split results.
- The descriptive regression passes through the origin because both variables are centred. The shaded interval resamples whole regions with replacement 9,999 times, holding rank scores fixed. It is conditional on the native reference draws. P values use the original regional sign-flip test, independent of the visualisation bins or bootstrap. The upper diagrams use the full observation distributions.
