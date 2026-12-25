# GEB v43 — integrated photographic ecology (2026-12-25)
 
[Main PDF](Cirsium_GEB_v43_Main.pdf) · [Main Word](Cirsium_GEB_v43_Main.docx) · [Supporting PDF](Cirsium_GEB_v43_Supporting.pdf) · [Supporting Word](Cirsium_GEB_v43_Supporting.docx)

Figures: [1](Fig1.pdf), [2](Fig2.pdf), [3](Fig3.pdf), [4](Fig4.pdf); [Fig. S1.1](FigS1.1.pdf), [Table S1.1](Table_S1_1_botanical_reference.csv).

## Revision
Based on [v42](../GEB_v42/README.md) (commit 29118cf8f6e587229efd8fa3dff266670d1fc21c, PR #345). The same three ecological results and four figures are retained; no new analyses or changed estimates.

- Discussion: each section connects what direct photographic phenotyping makes visible to its ecological interpretation: distributional resemblance consistent with convergence (R1), functional climate gradients in head orientation and colour (R2), and introductions as a large-scale natural experiment (R3). Repeated caveats and summaries are consolidated. Differentiation over generations remains a hypothesis, not an identified cause.
- Abstract, Introduction, Methods, Results and Conclusion aligned to the distributional question. R2 reports all three focal estimates, with their pointwise intervals and the full-family sensitivity in Appendix S3; R3 adds the existing equal-depth reference from S2.
- R1 primary cohort remains all 242 taxa and 29,161 pairs. The 81-taxon ≥40-observation restriction is only a sensitivity analysis in Appendix S3 (coefficient 0.03407, interval −0.00723 to 0.07537, versus 0.03718, 0.01975–0.05462 for the full cohort). The separate eligibility rule for the 1° regional R2 estimator (≥40 observations and ≥8 cells) is unchanged.
- Observed within-taxon variation (70.5%) is documented in S1, while Results summarize existing photographic measurement checks. No new figure or main table.

## Verification
- Abstract 226 words; body including headings 3,423 words (v42: 3,905); Discussion including Conclusion 1,156 words (v42: 1,472); 45 references, 4 figures, 0 main tables.
- All four embedded figures and their captions unchanged; separate figure PDFs/PNGs and supporting CSVs copied as the original Git blobs. Previous SI text retained in order, with two additional paragraphs using archived R1 outputs.
- Rendered main PDF 15 pages, SI 5 pages; page layout and figures visually checked. Source revision script: `python revise_v43.py ../GEB_v42/Cirsium_GEB_v42_Main.docx ../GEB_v42/Cirsium_GEB_v42_Supporting.docx Cirsium_GEB_v43_Main.docx Cirsium_GEB_v43_Supporting.docx`; render with LibreOffice.
- [v41 cover letter draft](../GEB_v41/Cirsium_GEB_v41_Cover_letter_DRAFT.pdf); author preparation [PR #341](https://github.com/zuizui0223/azami/pull/341); data/code reproduction [PR #344](https://github.com/zuizui0223/azami/pull/344). DOI, reviewer access, author approval and submission remain separate gates.
