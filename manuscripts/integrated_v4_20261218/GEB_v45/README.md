# GEB v45 — five-figure manuscript (2026-12-25)

[Main PDF](Cirsium_GEB_v45_Main.pdf) · [Main Word](Cirsium_GEB_v45_Main.docx) · [Supporting PDF](Cirsium_GEB_v45_Supporting.pdf) · [Supporting Word](Cirsium_GEB_v45_Supporting.docx)

## Figure sequence
| Figure | Subject | Relationship to v44 |
| --- | --- | --- |
| [1](Fig1.pdf) | Photographic detection, trait extraction and aggregation | Original photographic panels, expanded method labels |
| [2](Fig2.pdf) | Sampling geography: native genus-wide coverage, native/introduced C. arvense and C. vulgare | Original vector maps; separate panels |
| [3](Fig3.pdf) | R1 climatic resemblance | v44 Fig2 unchanged |
| [4](Fig4.pdf) | R2 trait-specific climatic gradients | v44 Fig3 unchanged |
| [5](Fig5.pdf) | R3 climatic novelty without substantial floral novelty | v44 Fig4 unchanged |

[Fig. S1.1](FigS1.1.pdf) · [Table S1.1](Table_S1_1_botanical_reference.csv)

Based on [v44](../GEB_v44/README.md) (commit 1efbf852a046f5950d7fd7a461f8c5d124501b4a, PR #347). No new analysis or changed estimates. Existing figures for R1, R2, R3 retain identical PDF and PNG Git blobs, as well as embedded Word image bytes. Their captions are unchanged except numbering. Split the old Fig1 using the archived vector PDF and original credited photograph; neither map cells nor underlying numerical measurements were changed. All maps retain 5° display cells (not 1° analysis grain). Main text renumbered and SI Appendix S2 updated at one reference from Fig. 4 to Fig. 5. All SI estimates and figures otherwise unchanged.

## Checks
- Main document 16 pages (five figures), SI 5 pages; visually verified figure and caption layout and text references.
- Reproduction: `python split_figures_v45.py ../GEB_v44/Fig1.pdf .`; `python revise_v45.py ../GEB_v44/Cirsium_GEB_v44_Main.docx ../GEB_v44/Cirsium_GEB_v44_Supporting.docx . Cirsium_GEB_v45_Main.docx Cirsium_GEB_v45_Supporting.docx`; render both with LibreOffice.
- The [v44](../GEB_v44/README.md) scientific narrative, references and conclusions remain the baseline. No data release or submission; author-side preparation and data/code archive remain separate gates.
