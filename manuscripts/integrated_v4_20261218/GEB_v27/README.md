# GEB v27 — geographical coverage and photographic phenotyping

Target: Global Ecology and Biogeography (Research Article). Not submitted. Based on GEB v26; retained analytical estimates are unchanged.

- [Main Word](Cirsium_GEB_v27_Main.docx) / [PDF](Cirsium_GEB_v27_Main.pdf)
- [Supporting Word](../GEB_v26/Cirsium_GEB_v26_Supporting.docx) / [PDF](../GEB_v26/Cirsium_GEB_v26_Supporting.pdf) (unchanged)
- [Cover letter](../GEB_v26/Cirsium_GEB_v26_Cover_letter.docx) (unchanged)
- Figure PDFs: [1](Fig1.pdf), [2](Fig2.pdf), [3](Fig3.pdf), [4](Fig4.pdf).
- [Figure 1 preview](Fig1.png)

Figure 1 foregrounds the actual photographic pipeline, mapped geographic coverage and the scale of the intertaxon comparison. Source photograph: archived Figure_1_real_photo_measurement_provenance.png (CC BY 4.0, Bobo-X, iNaturalist photo 532420148; attribution in caption). Geographic coverage: archived v10 figure1_cells_5deg.csv, showing native regional cohort and focal species coverage reference before complete-trait filtering. Cells with fewer than five observations omitted. These are not the exact R1 or current R3/R4 analytical cohorts; current denominators remain in the text. Land: Natural Earth public-domain outline. Pairwise summaries: analysis/v5/V18_R1_DISTRIBUTION_RESULTS_COUNT_AUDIT_20261209.md (29,161 pairs); descriptive overlap and containment are distinct quantities, not independent comparisons or direct evidence of convergence. The quantitative R1 results are retained in Results and Table S3 rather than duplicated in the introductory figure.

Figure 2 gives the three R2 gradients separate rows at the primary 1° spatial support; 5° estimates remain in Table S4. R2 is a main result linking intertaxon resemblance to within-taxon environmental gradients; pointwise intervals and the original multiplicity assessment are retained in the manuscript. Figure 3 contrasts climate and trait overlap across species with common scales and separately shows coverage. Figure 4 expresses niche-volume differences relative to the benchmark and separates frequency reallocation.

Rebuild: run `python redesign.py` with numpy, matplotlib, Pillow and python-docx installed in a repository checkout. Archived inputs are resolved from their original repository paths; no raw observations were newly downloaded or refitted. Render the DOCX to PDF using LibreOffice. Reviewed the 18-page manuscript rendering; SI and cover letter are inherited from v26.
