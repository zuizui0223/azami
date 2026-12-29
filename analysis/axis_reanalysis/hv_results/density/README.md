# Figure 5 | Density contours, shared density and individual cell ranks

[Print PDF](Fig5.pdf) · [PNG](Fig5.png) · [KDE grids](../figure5/inputs/) · [Cell scores](../empirical/points.csv)

![Figure 5](Fig5.png)

**Figure 5. Flower-head distributions overlap across contrasting climates.** Native (solid teal) and introduced (dashed orange) distributions are shown in (a, b) the first two native climate PCs and (c, d) chroma and head angle. Thick and thin contours enclose 50% and 95% of each two-dimensional marginal distribution. Purple shading gives the pointwise minimum of the normalized densities on a common linear scale. Darker regions contain a higher density shared by both ranges. Above each panel, containment gives the fraction of the introduced 95% hypervolume within the native 95% hypervolume. KDE overlap gives the integrated minimum of the two probability densities. Both percentages use all five climate variables or all three flower-head traits. (e, f) Each point represents one introduced 1° cell. Rarity ranks are centred within 20° regions. Lines show linear fits with conditional 95% region-bootstrap bands. P values for the centred rank correlations use regional sign flips and Holm correction across the two species.

Run python build.py with NumPy, pandas and Matplotlib. This uses the original marginal grids and shared plotting conventions. All four panels use the same 0–0.012 probability mass per 0.25 × 0.25 lattice cell. Checks verify contour closure and margins, marginal overlaps, 3D volume metrics and the correlations of unbinned ranks. The 2D views integrate over omitted trait or PC axes. They are distinct from fixed central sections.
