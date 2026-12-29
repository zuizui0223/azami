# Integrated manuscript archive

**Current working manuscript: [GEB v50](GEB_v50/README.md).** [Main PDF](GEB_v50/Cirsium_GEB_v50_Main.pdf) · [Word](GEB_v50/Cirsium_GEB_v50_Main.docx) · [SI PDF](GEB_v50/Cirsium_GEB_v50_Supporting.pdf) · [Word](GEB_v50/Cirsium_GEB_v50_Supporting.docx). Restored v49 prose; five figures copied from [v43](GEB_v43/README.md); [v42 analysis lock](GEB_v42/README.md). See [v41 archive](GEB_v41/README.md) for previous measurement and results.

<details>
<summary>Historical v4 integrated snapshot (17 December 2026)</summary>

# Floral similarity across climatic gradients in native and introduced thistles

Author review snapshot of 17 December 2026, archived on 18 December. [PDF](Cirsium_integrated_v4.pdf) · [Word](Cirsium_integrated_v4.docx). The last page lists outstanding submission materials. This snapshot preserves the previous Part I discussion and integrates the observation-level Part II analyses. It does not supersede subsequent changes to the adopted R1 pipeline.

## What the two unresolved sensitivity checks mean

Across all observations, the largest absolute Pearson correlation difference was 0.0161. For the exploratory ±0.05 margin all six 90% intervals were contained within the margin. A pooled estimate weights regions according to how often people recorded plants. Equal geographic weighting and restriction to common climate bins change the question as well as the precision. All 18 adjusted point estimates lie inside ±0.05. The following seven intervals extend beyond that margin and also include zero.

| Weighting | Species | Pair | Introduced minus native | 90% interval |
|---|---|---|---:|---:|
| Equal 1° cells | CA | Chroma–outline | +0.0192 | −0.0235 to +0.0628 |
| Equal 1° cells | CA | Angle–outline | +0.0475 | −0.0020 to +0.0965 |
| Equal 1° cells | CV | Angle–outline | +0.0166 | −0.0380 to +0.0685 |
| Shared climate, tertiles | CA | Angle–outline | +0.0194 | −0.0177 to +0.0578 |
| Shared climate, quartiles | CA | Angle–outline | +0.0208 | −0.0201 to +0.0654 |
| Shared climate, tertiles | CV | Chroma–angle | −0.0310 | −0.0641 to +0.0037 |
| Shared climate, quartiles | CV | Angle–outline | −0.0272 | −0.0685 to +0.0118 |

The unit of replication for these intervals is a 5° spatial block. Equal 1° cells means observations retain continuous traits and share one unit of weight per cell within each range. Under this weighting, the Kish effective record counts fall to 4,531 and 3,355 in CA and 3,984 and 4,065 in CV. These are weight diagnostics, not counts of independent observations. Matching climate bins changes eligible locations and weights. Neither adjustment establishes geographic invariance or a consistent breakdown of trait correlations.

## Files and checks

- [Equivalence methods](EQ_methods.md), [pair estimates](pairwise.csv), [joint tests](joint.csv), [matrix tests and effective counts](tests_cov3.csv) and [spatial prediction check](spatial_check.md).
- [R3 volume methods](METHODS.md), [volume summaries](summary.csv), [3D overlaps](overlap.csv), [fixed support methods](fixed_methods.md) and [dispersion controls](CV_methods.md).
- Run python verify.py from this folder to verify the equivalence summaries and SHA-256 manifest. Run python v4.py in a scratch copy with python-docx to rebuild the review document from the supplied text inputs and figures. figures4.py regenerates the climate and correlation panels with pandas, NumPy and Matplotlib. The 3D figure is a rendered input. Aggregate tables do not include raw photographs, observer IDs or observation coordinates.


</details>
