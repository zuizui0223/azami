# GEB v41 — final one-panel R1 figure (2026-12-23)

[Main PDF](Cirsium_GEB_v41_Main.pdf) · [Main Word](Cirsium_GEB_v41_Main.docx) · [Supporting PDF](Cirsium_GEB_v41_Supporting.pdf) · [Supporting Word](Cirsium_GEB_v41_Supporting.docx)

Figures: [1](Fig1.pdf), [2](Fig2.pdf), [3](Fig3.pdf), [4](Fig4.pdf); [Fig. S1.1](FigS1.1.pdf), [Table S1.1](Table_S1_1_botanical_reference.csv).
[Cover letter draft](Cirsium_GEB_v41_Cover_letter_DRAFT.pdf) ([Word](Cirsium_GEB_v41_Cover_letter_DRAFT.docx)).

## Changes from v40
- Adopt the approved single-panel Fig. 2. All 29,161 original pair hexagons and observed bin means are preserved; floral overlap is expressed in percent. The adjusted 0–0.9 affinity contrast (+4.7 percentage points, 95% deletion interval 2.5–6.8) is separate from unadjusted bin means.
- Remove the separate coefficient panel and pair-count strip. The caption explicitly reports the first and last bin counts (23,716 and 29); the 13,635 North America–Old World comparison remains in the R1 Results and Appendix S3 (beta 0.033, deletion interval 0.009–0.056; exact estimates in SI). No data or model changes.
- Preserve the full v40 scientific wording and four-figure structure. No Fig. 2 subpanel references remain. Fig. 1, Fig. 3, Fig. 4, SI, botanical CSV, cover letter and numerical sources are byte-identical to v40.

## Verification
Main PDF 13 pages; structured abstract 225 words; 42 references; four main figures. All embedded main figure images match the separate PNG assets. Verified caption count support against the archived R1 pair-bin table and the cross-continent result against Appendix S3. S1–S3 are unchanged. Render comparison shows only Fig. 2 and caption content changed; line numbering continues with the one-line shorter caption. The other 12 page content areas are pixel-identical. Reproduce the approved figure using recompose_fig2.py from the adjacent v40 figure, then revise_v41.py and render the Word file. The existing submission preparation in [PR #341](https://github.com/zuizui0223/azami/pull/341) remains separate; its numerical assets are applicable because no estimates changed. Author details, reviewer access, archive DOI and author approval are still pending. No journal submission or release performed.
