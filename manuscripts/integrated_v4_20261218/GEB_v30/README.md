> **Superseded by [GEB v31](../GEB_v31/README.md)** for manuscript review.

# GEB v30 — publication-oriented figure layout

Supersedes v29 for review. The v29 estimates and aggregate inputs remain unchanged; see ../GEB_v29/REPLAY_AND_DESIGN.md.

- No decorative running heads or footer slogans in the main manuscript or Supporting Information; page numbering remains.
- Figures 1–5 use a consistent 168 mm standalone width and a minimum 8 pt text size, and are embedded at the same left edge and width in the manuscript. Fig. 2 is reconstructed from the 1,077 archived vector hexagons, original fill colours/colour scale, and the verified bin means; the variance percentages are unchanged.
- Fig. 3 uses the real v29 adjusted-observation bin means, coefficients and pointwise intervals; no directional cartoon. Fig. 4 gives species columns and flower-head/climate rows, with full-distribution overlaps stated explicitly. Fig. 5 preserves the paired breadth estimates and the signed marginal density changes; the colour scale identifies the ranges in plain language.
- Main body, estimates, tables and Supporting Information content are unchanged; only captions 3–5 and visual presentation changed.

Rebuild: first populate ../GEB_v29/inputs/ according to its REPLAY_AND_DESIGN.md (including archived r1_all_pairs.pdf and bin CSVs), then run `python build_v30.py` and `python strip_running_heads.py`. Outputs appear in output/. Render Word files with LibreOffice. Main document embeds the plots at its available text width (165.6 mm).
