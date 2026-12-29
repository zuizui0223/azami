# GEB v51 — author-side submission handoff (29 December 2026)

**Scientific lock:** main `10232e998b77ea3972b320f5407104079ac6911d`. Title: *Climate and floral diversity in thistles: evidence for convergence across species and conservatism after introduction*. Research Article; not yet submitted. This branch changes only submission preparations. Main manuscript, SI and five figures remain byte-identical to the current lock. All previous v39 materials in PR history are superseded.

## Upload inventory

| Item | Source / status |
|---|---|
| Blinded main Word | ../Cirsium_GEB_v51_Main.docx (locked) |
| Blinded main PDF | ../Cirsium_GEB_v51_Main.pdf (review copy) |
| Separate Supporting Information | ../Cirsium_GEB_v51_Supporting.docx and PDF (locked; upload appropriate format) |
| Five figures | ../Fig1.pdf through ../Fig5.pdf (locked; highest-resolution files if requested; retain embedded figures and captions) |
| Separate botanical source table | ../Table_S1_1_botanical_reference.csv |
| Editor cover letter | Cirsium_GEB_v51_Cover_letter_DRAFT.pdf (editable Word counterpart; 194-word pitch; sign-off pending) |
| Identified title page | Cirsium_GEB_v51_Title_page_TEMPLATE.docx (complete privately; not part of blinded manuscript) |
| Data and code | PR #344 v51 internal candidate; not a public or reviewer-access deposit |

Official [GEB author guidelines](https://onlinelibrary.wiley.com/page/journal/14668238/homepage/forauthors.html), consulted 29 Dec 2026: Research Article structured abstract ≤300 words, running title <40 characters, separate PDF cover letter with interest paragraph <250 words, double-anonymous manuscript and separate title page, data and code accessible during review and durably archived for publication. Free-format submission is allowed. Submit via [Wiley Authors](https://authors.wiley.com/journal/GEB). A properly anonymized Dryad reviewer link can be used; GEB covers deposits up to 50 GB per current guidance. GitHub alone does not satisfy durable archive requirement.

## Numerical crosswalk

- Method: original head detection and angle/chroma extraction, legacy foreground mask with direct PCA-axis extents for outline; no GrabCut. Within-taxon standardized variance 63.0%.
- R1 / Fig. 3: 157,493 native observations, 241 taxa, 28,920 pairs; adjusted floral overlap +4.7618 percentage points [2.7729, 6.7507] across 0.9 affinity; 13,534 cross-continental pairs.
- R2 / Fig. 4: 153,527 observations / 7,112 taxon-cells / 63 taxa. Rainfall-angle +0.11625; radiation-angle -0.18392; precipitation-seasonality-chroma +0.20128. Three original conditional pointwise intervals exclude zero; only chroma Holm15 significant. Active SI seed sensitivity is retained; no new method or model adopted.
- R3 / Fig. 5: 160,762 matched observations; floral overlap 95.6% and 93.8% versus annual five-axis climate overlap 8.5% and 11.0%. No causal or genetic mechanism asserted.

## Before pressing submit

1. Confirm author list/order, institutional affiliations, one corresponding author, co-author contact information, ORCID, contributions, funding, acknowledgements, conflicts, ethics and permissions as applicable; fill title page privately. Confirm exclusive submission and all authors' consent.
2. Complete license/permission and anonymized reviewer-access gates in PR #344. Do not paste identifiable GitHub links into blinded documents; preserve actual photo attribution and obtain required permissions.
3. Check the Main and SI metadata, abstract, running title, file checksums and pending statement using `preflight.py`. The preflight checks file structure, not rights, author signature or full scientific reproduction.
4. After the archive is real and independently accessible to reviewers, replace the data availability placeholder in the authorized submission copy (not this scientific lock). Use an actual DOI and anonymized reviewer link. If restrictions are unavoidable, obtain editorial agreement and accurately explain them. Do not claim that the aggregate candidate alone supports all refits.
5. Confirm disclosure of material AI assistance as applicable under publisher policy, including author verification of any assisted analysis, code or manuscript content. Confirm the final cover letter and submission files before author submission.

Draft availability wording (only after verification): “Data and code supporting the reported analyses are archived at [actual persistent DOI]. Anonymized access during review is available at [verified private reviewer link]. [Describe approved access restrictions, if applicable.]”

No manuscript has been sent to GEB. No public data release or DOI has been created. Author declarations and archive access remain open.
