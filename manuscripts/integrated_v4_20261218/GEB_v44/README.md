# GEB v44 — final ecological narrative (2026-12-25)

[Main PDF](Cirsium_GEB_v44_Main.pdf) · [Main Word](Cirsium_GEB_v44_Main.docx) · [Supporting PDF](Cirsium_GEB_v44_Supporting.pdf) · [Supporting Word](Cirsium_GEB_v44_Supporting.docx)

Figures: [1](Fig1.pdf), [2](Fig2.pdf), [3](Fig3.pdf), [4](Fig4.pdf); [Fig. S1.1](FigS1.1.pdf), [Table S1.1](Table_S1_1_botanical_reference.csv).

## Scope and story
Based on [v43](../GEB_v43/README.md) (commit 564309ce6cd13ab11a03321b4ccf0c6aa124bfc6, PR #346). No new analysis or changed estimates. The title, all four figure files/captions, SI, R1/R3 numerical results, R2 coefficients/intervals and analytical specifications are unchanged.

- Five introduction paragraphs: floral ecology and convergence; complementary among-taxon and within-species comparisons; why Cirsium spans both timescales; the photographic pipeline and continuous trait distributions; three linked ecological questions.
- R1 and R2 remain the central findings. R2 is a pooled regional estimator centred within taxa, not a universal individual or single-species reaction norm. Main text reports the three gradients and chroma's stronger support; full-family and spatial sensitivities are retained in S3.
- R3 now asks whether occupancy of unfamiliar climates is accompanied by novel floral phenotypes, holding species identity fixed. The Results heading is "Climatic novelty without substantial floral novelty." The abstract foregrounds the 99.98%/98.58% exterior floral volume within native space, as well as 88.0%/92.6% native volume coverage.
- Discussion links multi-trait photographic distributions, convergence-consistent resemblance, floral function and the cross-continental natural experiment. It distinguishes realized phenotypic novelty from direct measurement of plasticity or heritable change; long-term differentiation remains an interpretation, not a proven mechanism.
- Three directly relevant verified references added: Agosta & Klemens (2008), doi:10.1111/j.1461-0248.2008.01237.x; Irimia et al. (2025), doi:10.1111/geb.70001; Velásquez-Puentes et al. (2023), doi:10.1111/geb.13730. The latter two are GEB papers on complementary trait–environment questions, not copied manuscript language.

## Verification
- Structured abstract 247 words; body including headings 3,412 words; Discussion including Conclusion 1,158 words; 48 references; four figures, zero main tables. Main PDF 15 pages, SI 5 pages.
- R1 all 242 taxa remains primary; 81-taxon >=40-observation analysis remains S3 sensitivity. R2 regional eligibility unchanged.
- Main DOCX embedded image bytes and four caption texts matched to v43, R1/R3 numeric paragraphs unchanged, R2 three estimates checked. Separate figures and SI Word/PDF copied as original v43 Git blobs. Rendered main PDF visually checked.
- Source: `python revise_v44.py ../GEB_v43/Cirsium_GEB_v43_Main.docx Cirsium_GEB_v44_Main.docx`; render with LibreOffice.
- [v41 cover letter draft](../GEB_v41/Cirsium_GEB_v41_Cover_letter_DRAFT.pdf); author-side submission prep [PR #341](https://github.com/zuizui0223/azami/pull/341); data/code reproduction [PR #344](https://github.com/zuizui0223/azami/pull/344). DOI, reviewer access, author approval and submission remain separate gates.
