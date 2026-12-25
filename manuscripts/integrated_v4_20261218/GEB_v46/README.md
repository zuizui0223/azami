# GEB v46 — photographic phenotyping workflow (2026-12-25)

[Main PDF](Cirsium_GEB_v46_Main.pdf) · [Main Word](Cirsium_GEB_v46_Main.docx) · [Supporting PDF](Cirsium_GEB_v46_Supporting.pdf) · [Supporting Word](Cirsium_GEB_v46_Supporting.docx)

## Figure sequence
| Figure | Purpose |
| --- | --- |
| [1](Fig1.pdf) | Explain how the photographic pipeline converts field images into continuous multivariate observation-level phenotypes: (a) labels, detection, scale; (b) actual head, three extraction principles and example outputs; (c) reflection, trait-specific screening, aggregation, and ecological data output. |
| [2](Fig2.pdf) | Global native sampling and separate native/introduced maps for the two focal species. Identical to v45. |
| [3](Fig3.pdf) | R1, climate-associated floral resemblance. Identical to v45. |
| [4](Fig4.pdf) | R2, three focal functional gradients, conditional pointwise intervals. Identical to v45. |
| [5](Fig5.pdf) | R3, climatic novelty without substantial floral novelty. Identical to v45. |

[Fig. S1.1](FigS1.1.pdf) · [Table S1.1](Table_S1_1_botanical_reference.csv)

## Design rationale
Published precedents: Twardochleb et al. (GEB, 2021, https://doi.org/10.1111/geb.13257) use a staged database-assembly workflow; Leão et al. (GEB, 2021, https://doi.org/10.1111/geb.13365) connect each stage to its spatial output; McKenzie, Church & Hopkins (Am Nat, 2026, https://doi.org/10.1086/739413) demonstrate large-scale iNaturalist flower colour extraction. These informed the input–process–output structure and use of real photographed measurements, not an imitation of their designs. The distinctive contribution here is direct continuous multivariate measurements across 242 taxa and within-species ranges, preserving variation rather than predicting a taxon average.

## Changes and checks
- Based on [v45](../GEB_v45/README.md), commit 23cfc327c23578e8ae5d45f253bcb7963d8c0a60. The original credited C. pannonicum image and archived trait values are reused; a software reflection is illustrated, not an independent photographed specimen. The archived example is natively low resolution; no artificial enhancement. The native and focal cohorts overlap (76,435 observations).
- Consolidated four photographic-phenotyping paragraphs, added panel cross-references and revised Fig. 1 caption only. Abstract, results, ecological interpretation, references and all captions for Figs. 2–5 are unchanged.
- Verified four embedded ecological image hashes unchanged and preserved standalone ecological figure PDF/PNG blobs and SI DOCX/PDF blobs. Rendered main (16 pages); Fig. 1 and caption fit on page 12. No new analyses, estimates or data release.
- Reproduction: `python build_fig1.py ../GEB_v44/Fig1.pdf Fig1.pdf`; `python revise_v46.py ../GEB_v45/Cirsium_GEB_v45_Main.docx Fig1.png Cirsium_GEB_v46_Main.docx`; render DOCX with LibreOffice. SI is a byte-identical copy of v45. The map visualization still uses 5° cells; R2 primary analysis uses 1°.
