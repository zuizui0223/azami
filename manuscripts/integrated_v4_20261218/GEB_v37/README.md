# GEB v37 — concise ecological manuscript

Revision of [v36](../GEB_v36/README.md). The primary ecological story is R1 climate-associated floral resemblance (consistent with convergence), R2 the three functionally interpretable regional gradients, and R3 introduction as a large-scale natural experiment testing the prediction of strong, uniform plasticity. Photographic phenotyping is concentrated in Fig. 1 and a concise results subsection (repeatability, independent botanical comparisons, observed intraspecific variance); detailed methods and verification remain in Appendix S1.

## Changes
- Abstract 232 words including headings (v36 280). Text from title to conclusion, including abstract and headings, 2,795 vs 4,613 whitespace-delimited words. Main PDF 13 pages vs 16, supporting PDF 7 vs 10. Four figures; Figs. 2–3 unchanged. Fig. 1 removes the nested photo-variance panel, enlarges the native map and retains botanical comparisons as panels c,d. Photo-variance estimates and technical sensitivity remain documented in Appendix S1.
- Fig. 4 restores the original v36 density-contour comparison at the author's request. Native geographical benchmarks remain in the Results and Appendix S2. The alternative overlap-point plot is preserved in the preceding v37 commit.
- R4 conditional climate breadth and geographic-transfer/season-of-observation analyses removed from submission SI, retained intact in [v36 SI](../GEB_v36/Cirsium_GEB_v36_Supporting.pdf). S4 renumbered S3, and main text/legends updated. No new biological analyses or altered estimates.
- The 19-taxon botanical verification remains descriptive (P=0.0789); technical reproducibility checks and original 11-taxon Fig. 1 comparison retained separately.

Reproduce: run `python revise_v37.py` then `python redraw_figure1.py` from this package with the adjacent GEB_v36 directory present. Main and SI rendered and page layouts checked. Draft for author review, not merged or submitted.
