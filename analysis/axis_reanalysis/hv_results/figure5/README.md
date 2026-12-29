# Figure 5

[Print PDF](Fig5.pdf) · [Preview](Fig5.png) · [Full-dimensional estimates](../volume_summary.csv)

![Figure 5. Containment and density overlap of native and introduced ranges](Fig5.png)

**Figure 5. Introduced populations occupy climates largely outside the native climatic hypervolume while retaining most flower-head variation within the native trait hypervolume.** (a) Purple bars show the percentage of the introduced 95% highest-density region contained within the corresponding native region for five annual climate variables and three flower-head traits. Grey shows the remainder. The adjacent column gives the integrated minimum of the two normalized kernel density estimates (KDEs). (b, c) The first two native climate principal components and (d, e) head angle and chroma illustrate the distributions in two dimensions. Thick and thin contours enclose 50% and 95% of each marginal density. Purple shading shows the pointwise minimum of the two marginal densities. All percentages in (a) use the full dimensions. Native and introduced sample sizes were 45,800 and 40,479 for *Cirsium arvense* and 30,494 and 43,989 for *C. vulgare*, respectively.

## Reproduction

Run `python build_f5.py` with NumPy and Matplotlib. The original R3 marginal grids and main summary are in inputs/. Estimates come from [the fixed-cohort R3 comparison](https://github.com/zuizui0223/azami/actions/runs/52544986744) using 95% mass. The script averages the three five-dimensional integration batches and checks all four KDE overlaps. Containment describes volume, not a count of observations. In particular 100% refers to the fitted grid. No exterior subset or historical extent measure enters the bars.
