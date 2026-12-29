# Figure 5 | Empirical three-dimensional regions and cell ranks

[PDF](Fig5.pdf) · [PNG](Fig5.png) · [Interactive 3D view](Explore.html) (download and open locally) · [Cell ranks](points.csv) · [Analysis run](https://github.com/zuizui0223/azami/actions/runs/52554905006)

![Native and introduced 95% regions and unbinned cell ranks](Fig5.png)

**Figure 5. Flower-head distributions remain largely within native trait space despite shifts in occupied climate.** (a–d) Each point marks a grid cell in the native or introduced 95% highest-density region. Colour identifies membership in three dimensions before projection. Bold values give the percentage of introduced volume within native space and the integrated probability overlap for the displayed axes. The smaller line reports the separate five-variable climate analysis. Climate axes are three standardized native climate PCs. Flower-head axes are standardized head angle, chroma and outline ratio. (e, f) Each point represents one introduced 1° cell. Both axes give percentile ranks of rarity relative to native cells, centred within 20° regions. Fitted lines and conditional 95% regional bootstrap bands use the unbinned ranks. P values for the centred rank correlations use regional sign flips and Holm correction across species.

## Reproduction

Run `python build.py` with NumPy, pandas and Matplotlib. Source data are the [fixed-cohort calculation](../../f5_data.py), [volume estimates](../volume_summary.csv) and [paired rank analysis](../rarity/README.md). The grid spacing is 0.25 SD. For each NPZ file, coordinates equal (index + origin) × step. Codes 1, 2 and 3 indicate native only, introduced only and both. Subscripts 0 and 1 indicate C. arvense and C. vulgare. Plotted volumes are scaled to fit each panel. Perspective and occlusion affect the apparent area. The reported percentages use all 3D voxels. The five-variable estimates use the original integration batches. Complete containment on a fitted lattice does not imply that every individual lies inside the region.

The lower panels use all 893 and 1,176 eligible cells, without jitter, binning or decile averaging. Only centred scores are exported, without locations. The association in C. vulgare concerns cell medians. Individual observations did not show a significant association in either species. No between-species test was performed.
