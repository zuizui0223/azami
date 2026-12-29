# Figure 5 | Central sections and cell-level rarity

[PDF](Fig5.pdf) · [PNG](Fig5.png) · [Underlying 3D grids and cell ranks](../empirical/) · [Source run](https://github.com/zuizui0223/azami/actions/runs/52554905006)

![Figure 5](Fig5.png)

**Figure 5. Flower-head traits largely occupy native trait space in introduced ranges across contrasting climates.** (a, b) Central sections through the 95% highest-density regions of three standardized native climate PCs at PC3 = 0. (c, d) Sections through three-dimensional flower-head regions at the native mean outline ratio. Purple shows the intersection in each section. Percentages above the sections are computed separately across all five climate variables or all three traits. Containment is the percentage of the introduced 95% volume within the native 95% volume. KDE overlap is the integrated minimum of the normalized densities. Section areas cannot be used to read off either statistic. (e, f) Each point represents an introduced 1° cell. Both coordinates are rarity ranks centred within 20° regions, in percentile points. Lines show linear fits with conditional 95% region-bootstrap bands. P values for rank correlations use regional sign flips and Holm correction across the two species.

Run python build.py with NumPy, SciPy, pandas and matplotlib. The script uses the existing empirical grids and unbinned cell ranks. For legibility, the contours interpolate the section masks using a Gaussian filter of 0.77 grid steps and cubic interpolation constrained to preserve membership at the original grid centres. No volume estimates use these display contours. The full three-PC containment estimates are 50.7% and 37.8%. The five-variable estimates are 22.2% and 17.0%.
