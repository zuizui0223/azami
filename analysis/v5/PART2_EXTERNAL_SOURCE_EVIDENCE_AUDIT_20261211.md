# Part II: independent source and early recruitment evidence audit (2026-12-11)

## Scope and reproducibility
Follow-up to continuous source-mixture compatibility (a93c4bba), not additional fitting of the focal photograph cohort, ancestry estimation, or a meta-analysis. Inspected published/preprint source tables. Reconstructed eight RADseq sample metadata rows, five ribosomal accession metadata rows and 36 experimental term rows. The supplied azami_external_evidence.zip contains CSVs, Python code, README and receipt. SHA256 fe1f0dc085988cbed141e0c6ec8434164de70fae1a394211e2630e02a00220ca; ZIP CRC verified. Script SHA256 7a5884ca365d41249205538093f9c4abe490ffe9981cfd076d72a74113d529ec. Second execution reproduced all three CSVs and receipt byte-identically. No individual-level raw data or sequences were newly obtained. PDF screenshots were unavailable; final RADseq supplement and accession-level database records could not be retrieved. Conclusions limited to inspected text tables. No main/Part I/manuscript edits.

## 1. Ancient origin is not modern invasion ancestry
Bureš et al. (2024) supports the allopolyploid, hybrid-derived origin of C. vulgare (2n=68). The inspected 2023 preprint Supplementary Table S1 (https://doi.org/10.21203/rs.3.rs-3491184/v1) contains eight focal samples: Czechia four, Austria one, Slovakia one, Albania one, Turkey one; North America zero. BioProject PRJNA1032292 (https://www.ncbi.nlm.nih.gov/bioproject/PRJNA1032292). This is a phylogenetic sample panel, not a native-introduced population genomic panel. Coverage audit does not establish the absence of any other genetic datasets. Ancient parental lineages and historical donor populations are distinct; avoid using ribosomal or plastid markers alone as estimates of admixture between recent sources.

Kelch & Baldwin (2003), Phylogeny and ecological radiation of New World thistles (Cirsium, Cardueae-Compositae) based on ITS and ETS rDNA sequence data, Table 1, versus Slotta et al. (2012), Table 1 (https://doi.org/10.3390/plants1020061):
- CA in this bullet denotes California locality, not C. arvense: C. vulgare DGK01.036, ITS AF443715 and ETS AF443767.
- French C. vulgare DGK01.038, ITS AF443716, ETS AF443768 in original table versus AF443738 in later table; AF443738 is listed for C. douglasii. Treat as metadata discrepancy; no inference about sequences used by the authors or validity of their phylogeny.
- Later three sample labels contain two from the same voucher (48794) and one from 48812. They are not three demonstrated independent source populations.
- Accession database record requests failed, so no alignment, sequence identity calculation or ancestry estimate was performed.

## 2. Independent recruitment experiment
Poll et al. (2009), Diversity and Distributions 15:254–265 (https://doi.org/10.1111/j.1472-4642.2008.00540.x), Tables 3 and 5. Separate native Swiss and introduced Oregon field-sowing sites, local low/high altitude seed origins, disturbed/undisturbed treatments. Cumulative seedling recruitment over the growing season, not measured floral colour, adult fitness, or a cross-continental common garden. Extracted all 24 terms from Table 3 and all 12 from Table 5. Compute SS_term/(SS_term+SS_residual), a descriptive term-to-residual ratio (partial eta-squared arithmetic), not total R-squared or causal explained fraction. No pooling of SS across separate models and no new tests of range interaction.

| Species | Term | Native | Introduced |
|---|---|---:|---:|
| C. arvense | disturbance | .631879 | .146032 |
| C. arvense | altitude | .284133 | [0,.003704) |
| C. vulgare | disturbance | .584574 | .005008 |
| C. vulgare | altitude | .328228 | .159379 |
| CA+CV | disturbance | .650626 | .023179 |
| CA+CV | altitude | .279541 | .433237 |
| CA+CV | seed origin altitude | .026105 | .006734 |

One extracted Table 5 introduced altitude-by-species row has inconsistent SS and F: df=1, SS=6.7, F=3.5, residual df=63, SS=59.0; SS ratio .101979, F ratio .052632. Could be text extraction/transcription, not a verified error in the publication. Preserve flag; do not interpret row; original page image not retrieved. Retain censored SS bounds instead of imputed zero. Remaining exact arithmetic verified and F comparisons checked with rounding tolerance.

## Interpretation and next constraint
Independent experimental evidence establishes that recruitment filters can differ between ranges before flowering. It does not demonstrate chroma-dependent recruitment, distinguish seed-source ancestry from plasticity, or validate an adaptive mechanism for the CV photograph pattern. The native and introduced sites and local seed-origin panels differ. Neither these term ratios nor the nonsignificant seed-origin term prove genetic variation absent. A genuine link requires source-verified plants, calibrated individual phenotypes, stage information, and fitness measurements. Existing PR246 C. palustre drought/colour experiment is complementary plausibility evidence, not focal CV confirmation. Do not add arbitrary mixture or climate models. For existing imagery, the next independent diagnostic is CV chroma sensitivity to archived photo/head counts and stage/measurement composition (PR257 addressed CA angle). Preserve all negative results and the distinction between observed geographic recurrence and causal invasion effects.
