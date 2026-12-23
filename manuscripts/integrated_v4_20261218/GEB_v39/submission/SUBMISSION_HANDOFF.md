# GEB v39 — author-side submission preparation (23 December 2026)

## Frozen scientific version
Use the v39 main manuscript and supporting information from PR #340 (commit dd4d72edce3e6fcd6c67610e377f3d8eba80fd7e). No scientific results, figures or SI have been revised in this handoff. The story is climate-associated floral resemblance (R1), functionally interpretable within-taxon climatic gradients (R2), and the shorter-timescale natural experiment of introductions (R3). M is the photographic method and technical evidence.

## Submission files
| File | Status |
|---|---|
| ../Cirsium_GEB_v39_Main.docx | Anonymous manuscript; final data access statement still requires real archive details |
| ../Cirsium_GEB_v39_Supporting.docx | Anonymous supporting information (three appendices, one supporting figure and three tables) |
| ../Fig1.pdf through ../Fig4.pdf | Four final figures (upload individually if requested); retain the existing manuscript captions |
| ../Table_S1_1_botanical_reference.csv | Separate supporting table |
| Cirsium_GEB_v39_Cover_letter_DRAFT.pdf | Updated one-page editor letter; author sign-off required |
| Cirsium_GEB_v39_Title_page_TEMPLATE.docx | Separate title page; fill agreed names, affiliations, contact and declarations privately |
| Data and code archive | Aggregate subset prepared; full reproducibility inputs and access remain pending |

Consult the [official GEB author guidelines](https://onlinelibrary.wiley.com/page/journal/14668238/homepage/forauthors.html) at submission. The journal requires data and code access during review and an enduring archive upon publication; GitHub by itself is not permanent archival storage. GEB's Dryad partnership covers up to 50 GB; anonymous reviewer access can be arranged through a reviewer link. Verify limits and access controls in the actual submission workflow. Cover letter: separate PDF and a short editor-facing explanation of significance (this draft's pitch is 173 words). Do not paste the author page into anonymous manuscript files.

## Data candidate and validation
The allowlist in source_manifest.json is tied to the frozen manuscript commit, with Git blob ID, SHA-256 and byte size. Rebuild locally from a checkout:
```sh
python manuscripts/integrated_v4_20261218/GEB_v39/submission/build_aggregate_candidate.py --repo . --output Cirsium_v39_aggregate_candidate.zip
unzip Cirsium_v39_aggregate_candidate.zip -d candidate
python candidate/validate_aggregates.py
```
Verified on 23 December: 19 source objects plus README and validator, 165895 bytes, SHA-256 bf832ffbee94327f49a02859ecfdff4beed446152957d06402305b9f96f76362. Map cohort totals and cell threshold, R1 pair count and effect, R2 1-degree focal coefficients/sign counts, R3 floral/climatic overlap and native geographic benchmark, and the normalized marginal plotting grids passed. Source files include some retained historical columns/5-degree sensitivity; these are not new main results. This is an aggregate evidence candidate only, not a complete reproducibility package. Exterior volume coverage and the observation-level refits are not reproduced by this candidate. The ZIP remains unsubmitted and is intentionally not added to the repository; the builder can reconstruct it from existing objects.

## Before depositing
1. Confirm rights and sources for observation-level derived phenotypes, climate inputs and range labels needed to refit models; document licensing and minimize identifying fields. Keep raw third-party photos, protected coordinates, credentials and personally identifying information out of the release. Establish permitted alternative access for restricted materials, with editorial agreement where needed.
2. Package the exact analytical and figure scripts, environment and dependencies, cohort definitions, source provenance, and minimum adequate inputs. The aggregates alone are not sufficient to refit R1–R3 or reproduce every SI result.
3. After author approval, prepare a Dryad deposit (or an appropriate archival alternative), confirm DOI and anonymous reviewer access. The prior V2/V4 archive work is not a DOI for v39. No new public data release has been authorized.
4. Test reviewer access without an author account. Replace manuscript placeholder with the actual verified information; do not introduce identifying links during anonymous review.

Proposed data availability wording **only after actual access is established**: “The data and code supporting this study are archived at [DOI]. During peer review, anonymized access is available at [reviewer link]. [Describe confirmed restrictions and approved alternative access, if any.]”

## Author approvals still needed
Agreed author order and affiliations, corresponding author, funding and acknowledgments, contribution/conflict declarations, image/data rights, archive choice and final cover letter. Do not enter guessed details or submit on behalf of authors before approval.
