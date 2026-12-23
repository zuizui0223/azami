# GEB v39 — final manuscript candidate (2026-12-23)

[Main PDF](Cirsium_GEB_v39_Main.pdf) · [Main Word](Cirsium_GEB_v39_Main.docx) · [SI PDF](Cirsium_GEB_v39_Supporting.pdf) · [SI Word](Cirsium_GEB_v39_Supporting.docx)

Four main figures: [Fig. 1](Fig1.pdf), [Fig. 2](Fig2.pdf), [Fig. 3](Fig3.pdf), [Fig. 4](Fig4.pdf). Supporting figure: [Fig. S1.1](FigS1.1.pdf). [Table S1.1 botanical source CSV](Table_S1_1_botanical_reference.csv).

## Final changes
- Fig. 1 retains the photographic phenotype workflow and native intertaxon map; adds separate native/introduced maps for both focal species from the exact R3 cohorts. All maps use a Lambert cylindrical equal-area projection; 5° cells are for visualization only. Native intertaxon map: 157,708 of 157,822 records displayed in cells containing at least five records.
- Fig. 3(d) now displays all 15 observed 1° partial coefficients and pointwise 95% intervals with a common zero line; three ecologically interpretable contrasts highlighted. Fig. 3(a–c) retain observed binned data and original model estimates. [Coefficient archive](r2_intervals.csv) preserves both resolutions; 1° is the primary gridded R2 analysis, historical 5° sensitivity is archived in v38.
- R1 and R3 remain observation-distribution comparisons; original Fig. 2 and Fig. 4 preserved byte-for-byte. Condensed SI retains methodological checks, botanical comparisons and essential R1–R3 sensitivity results. Removed the duplicate three-row R2 table; full intervals appear in Fig. 3(d).
- No changes to the principal ecological estimates. The 1° full-family conditional-normal Holm sensitivity is disclosed in Appendix S3 (three focal adjusted P = 0.536, 0.209, 0.00761); the original 30-test and retrospective three-contrast assessments remain disclosed.
- Clarified overlapping cohorts, map display counts, holdout median floral overlap, supplement numbering and equatorial scales.

## Map data verification

[Actions run 51230458092](https://github.com/zuizui0223/azami/actions/runs/51230458092) completed successfully. Artifact 17619909813 ZIP SHA-256 verified: `c933ea4c6cf0be9e4fff92d07275108f8f4d8efee70a4abf45976803331ac78a`. The verified 5° aggregates and totals are [cells](focal_range_cells_5deg.csv) and [totals](focal_range_totals.csv). No individual coordinates are included.

| Species | Range | R3 observations | Mapped observations | Cells |
|---|---|---:|---:|---:|
| C. arvense | Native | 45,875 | 45,797 | 126 |
| C. arvense | Introduced | 40,577 | 40,547 | 72 |
| C. vulgare | Native | 30,560 | 30,503 | 85 |
| C. vulgare | Introduced | 44,077 | 44,031 | 101 |
| Total | | 161,089 | 160,878 | 384 range-labelled cells |

## Preflight

Main: 13 rendered pages including four figures; 2,708 words through conclusion including abstract and headings; 2,442 words Introduction through conclusion; 232-word structured abstract, 42 references. SI: 5 pages, three appendices, one figure and three tables (one separate CSV). All figure captions, in-text references and numerical cohort counts checked against the exact artifacts. All four embedded figure images and the SI figure are byte-identical to their corresponding PNGs. Rendered main and SI pages visually inspected with no figure/caption split, clipping or overflow. Initial GEB format follows the [official author guidelines](https://onlinelibrary.wiley.com/page/journal/14668238/homepage/forauthors.html): running title, structured abstract, keywords, continuous line numbering, separate SI, end-placed four figures, appendix-specific numbering and equal-area maps with scales. Photos are illustrative uncalibrated crops, not absolute-size measurements.

**Remaining author-side submission items (not a scientific or merge blocker):** separate title page/author details and declarations, enduring data/code repository DOI and anonymized reviewer link, author-approved cover letter and confirmation of references/permissions at actual submission. Not submitted or published.

## Reproduction

Run `redraw_fig1.py` (using the verified map aggregates; original photograph workflow from v38), `redraw_fig3.py`, then `revise_v39.py` with adjacent GEB_v38 files. Fig. 2 and Fig. 4 and supporting plot are unchanged from v38. Render the Word files to PDF. Archived 5° sensitivity, earlier exploratory analyses and full evidence remain in v38 and earlier versions.
