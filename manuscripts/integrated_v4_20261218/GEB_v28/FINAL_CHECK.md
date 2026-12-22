# GEB v28 final review — 2026-12-22

## Figures and scientific narrative
- Fig. 1: actual archived source photograph, image-referenced angle, chroma, projected outline, native regional sampling, focal-species reference coverage and analytical sample sizes. Maps now Lambert cylindrical equal-area (30° standard parallel), graticules and equatorial scale; source counts and license attribution unchanged.
- Fig. 2: all 29,161 native taxon pairs (157,822 observations, 242 taxa) and 70.5% within-taxon variance. Aggregate original-data replay retained; no cherry-picked pairs. The binned line describes the association, not causal convergence.
- Fig. 3: R2's three primary gradients (annual rainfall–angle +0.117, solar radiation–angle −0.190, rainfall seasonality–chroma +0.206). Pointwise coefficient uncertainty retained, and 5° replication in SI.
- Fig. 4: original replayed two-dimensional marginal contours (50%, 95%); full-dimensional overlap labels retained: floral 0.955/0.938 and annual climate 0.084/0.109.
- Fig. 5: whole-species and matched-flower climate-volume shifts + frequency redistribution within shared floral space. Legend now identifies coloured and grey parts correctly. Table 1 preserves all availability backgrounds instead of repeating them graphically.
- Main and SI references updated together; all eight SI tables explicitly cited. Table data rows unchanged. R2 remains a principal result, not an exploratory appendix. Main conclusion retains distinction between long-term differentiation and uniform short-term developmental response.

## Format
Checked [GEB author guidelines](https://onlinelibrary.wiley.com/page/journal/14668238/homepage/forauthors.html): structured abstract 279 words (headings included by local count), body about 4,900 words, 43 main references, five figures + one table, eight alphabetical keywords, 29-character running title, continuous line numbers, separate supporting file. Lower-case panel labels, descriptive captions, equal-area world maps, Table Sx.y and Appendix Sx numbering. Moved the SI-only hypervolume reference to the supplement. Trimmed duplicate R1/R2/R4 wording and removed detector precision/recall as an unrelated caveat; retained technical quality screening and repeat-photo agreement.
Rendered 19 main pages and six SI pages, inspected figures and overall pages. This is a working manuscript merge, not certification of actual submission. Permanent archive identifiers, derived-data access, photograph permissions as applicable, author details/declarations and cover letter require final author confirmation. No data release or journal submission performed.

## Rebuild final production pass
The original v28 version is retained at commit 612cf68b38d2c15896e0f5e19fee9c59a0b898f4. Place the final two Python scripts in a scratch directory. From the original commit, copy the following into the scratch root:
- GEB_v28/Cirsium_GEB_v28_Main.docx, build_v28.py, r1_all_pairs.pdf, part2_density.pdf
- GEB_v27/redesign.py
- GEB_v26/Cirsium_GEB_v26_Supporting.docx
- To source/photo_source.png: legacy/v3/reproducibility/figures/source/Figure_1_real_photo_measurement_provenance.png
- To source/land.json: legacy/v3/reproducibility/figures/source/natural_earth_110m_land_outline.json
- To source/map_cells.csv: manuscripts/v5_two_part_20261126/v10_validation/figure1_cells_5deg.csv

Create final/ and run python format_figures.py then python finalize_docx.py with numpy, matplotlib, Pillow, PyMuPDF and python-docx. Render the two DOCX files with LibreOffice. Original measurements, tables and source replays are preserved; formatting only.
