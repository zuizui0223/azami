# GEB v42 — strengthened methods and ecological interpretation (2026-12-25)

[Main PDF](Cirsium_GEB_v42_Main.pdf) · [Main Word](Cirsium_GEB_v42_Main.docx) · [Supporting PDF](Cirsium_GEB_v42_Supporting.pdf) · [Supporting Word](Cirsium_GEB_v42_Supporting.docx)

Figures: [1](Fig1.pdf), [2](Fig2.pdf), [3](Fig3.pdf), [4](Fig4.pdf); [Fig. S1.1](FigS1.1.pdf), [Table S1.1](Table_S1_1_botanical_reference.csv).

## Scope
Based on [v41](../GEB_v41/README.md) (main merge 684687e8f4a698d596ef8aaced2977579072408f). No new analysis or changed estimates. The title, structured abstract, Results, Conclusion and all four captions are preserved.

- Introduction: direct photographic phenotyping rather than taxon-level predictions; preserve continuous, multivariate trait distributions.
- Methods: foreground and floral pixel selection, crop and mirror checks, repeated-photo and botanical validation, density overlap, dyad comparison, within-taxon regional projection, native holdout and exterior coverage benchmarks. Clarified within-taxon centring and retrospective selection of focal R2 associations. All additions describe the existing pipeline and SI.
- Discussion: ecological meaning of climate-associated resemblance despite within-taxon diversity, the relationship of regional gradients to shared repertoires, rainfall/radiation protection and display mechanisms, precipitation seasonality and pigmentation, and introductions as a complementary large-scale natural experiment. Differentiation over generations remains a hypothesis, not a proven cause.
- Added verified publications Schiller et al. 2021 (10.1038/s41598-021-95616-0), Laughlin et al. 2012 (10.1111/j.1461-0248.2012.01852.x), and Møller et al. 2026 (10.1111/geb.70200). No new limitation section or redundant table.

## Verification
- Body (Introduction through Conclusion, whitespace-token count including headings): 2,480 → 3,905. Structured abstract unchanged (225 words), 42 → 45 references, 4 figures, 0 main tables.
- Main DOCX Results and captions identical by paragraph comparison; all four embedded image byte streams identical. Separate figure PDFs/PNGs, SI Word/PDF, supporting tables and map/coefficient CSVs are identical Git blobs copied from v41.
- Rendered main PDF: 16 pages; checked page layout and all four figures. Source revision script: `python revise_v42.py ../GEB_v41/Cirsium_GEB_v41_Main.docx Cirsium_GEB_v42_Main.docx`; render using LibreOffice. 
- [v41 cover letter draft](../GEB_v41/Cirsium_GEB_v41_Cover_letter_DRAFT.pdf) remains available; author-side submission preparation [PR #341](https://github.com/zuizui0223/azami/pull/341), data/code reproduction [PR #344](https://github.com/zuizui0223/azami/pull/344). DOI, reviewer access, author approval and submission remain separate gates.
