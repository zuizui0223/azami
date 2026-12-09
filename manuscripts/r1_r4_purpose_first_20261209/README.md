# R1–R4 purpose-first manuscript revision — 2026-12-09

Author-review candidate. The new text is an aggregate-based replacement for the analytical sections, not the private V14.3 Word binary or a submission-ready manuscript. No protected observations, coordinates, photos, keys, or new empirical fits. This branch is based on PR199; external branch/artifact evidence is referenced, not silently merged. Keep V14.3, V18 and V19 source results unchanged.

## Revised text and figures

[English abstract, introduction, analytical methods, results and discussion](REVISED_TEXT.md)

### Figure 2. Climate-associated resemblance of observed phenotypic distributions
![R1](FIGURE_2_R1.svg)

Whole-range climate affinity versus joint trait density overlap for 29,161 unordered pairs across 242 accepted taxa (157,822 observations); unadjusted and count-adjusted estimates from the same fixed bandwidth and trait-space quadrature. The three Shapley covariance allocations add to the joint correlation; they are not separate correlation coefficients, percentages, effects on fitness or causal components. Intervals are pointwise conditional delete-modeled-block 95% intervals. All three trait-component difference tests remain unperformed. Source: [module bridge run 48254307784](https://github.com/zuizui0223/azami/actions/runs/48254307784), aggregate 16260436870, [result record](https://github.com/zuizui0223/azami/blob/db8078a439b786f3935c96504659d2e94b1e2f7c/analysis/v5/R1_R2_MODULE_BRIDGE_RESULTS_20261209.md). HDR Jaccard, geography-matched regional, null grid-free and genuine nuclear panel sensitivities remain in supporting material and summarized in the text.

### Figure 3. Directional climatic associations and taxonomic hierarchy
![R2](FIGURE_3_R2.svg)

All 45 V18 coefficients across five climate axes, three photographic traits and three levels (among, within, among minus within). A colored cell encodes a standardized signed coefficient, not significance. Outlined, dotted cells are the five Holm-supported coefficients/contrasts in BOTH original conditional inference procedures. The three panels do not constitute independent analyses. Use the full coefficient intervals and two uncertainty families in supporting data. Endpoint-specific counts: angle 170,064, chroma 186,436, outline 176,047; same 242 taxon roster. Broad shared-geography adjustment yielded no coefficient supported by both procedures. [Displayed data](FIGURE_3_SIGNED_COEFFICIENTS.csv); values are transcribed at the six-decimal precision of the verified V18 register. Source: [run 48210031087](https://github.com/zuizui0223/azami/actions/runs/48210031087), aggregate 16240877050, common242_original; [V18 register](https://github.com/zuizui0223/azami/blob/analysis/v143-v18-regional-covariance-20261209/analysis/v5/V18_PART1_RESULTS_AND_R2_LOCK_20261209.md). The completed PR200 fixed-space distribution model is sensitivity evidence, not selected as the primary model.

### Figure 4. Shared phenotype space in novel climates
![R3](FIGURE_4_R3.svg)

Fraction of estimated novel-climate phenotype volume also inside the contemporary native 95% phenotype region. Original V14.3 regional hypervolume results and the raw-observation V19 HDR sensitivity are separately marked; both display 97.5% geographic-block intervals, but represent different sampled distributions and numerical procedures. The vertical 50% guide denotes the original operational majority criterion, not equivalence. Raw HDR volume, density overlap and actual record membership have different denominators. Source: [frozen trait intervals](https://github.com/zuizui0223/azami/blob/main/manuscripts/v5_two_part_20261126/part2_direct_trait_hypervolume_intervals_20261201.csv), and [run 48249021712](https://github.com/zuizui0223/azami/actions/runs/48249021712), aggregate 16257407694. The text separately reports the original occupied climate-volume ratios (introduced/native); they are not trait-space sharing percentages.

### Figure 5. Relative representation of low-chroma phenotypes and the failed transfer check
![R4](FIGURE_5_R4.svg)

Upper: original equal-cell-weighted low-chroma frequencies, within geographically paired introduced analogous versus novel climatic contexts; each species uses its own fixed native reference q20. Displayed Holm P values refer to the original whole-region paired sign reversals, not a test of the difference between species. Lower: in the separate raw local *C. vulgare* comparison, observed frequency contrast and predictions from native-only climate and space-plus-climate models on the same support (equal geographic stratum weights, conditional 95% intervals from the transfer aggregate). The two predictions have the opposite sign to the observed contrast. Do not connect the top and bottom as if they used identical cohorts. Source: [original marginal table](https://github.com/zuizui0223/azami/blob/main/manuscripts/v5_two_part_20261126/part2_direct_marginal_20261201.csv) and [native-model transfer run 48251332048](https://github.com/zuizui0223/azami/actions/runs/48251332048), aggregate 16258872479. The observer-balanced and CA sensitivity results are in the revised text; full non-confirmation and dependence-validation results remain in PR183 and PR198.

## Verification and production status

Downloaded aggregate ZIPs matched the API SHA256 and passed ZIP CRC checks in this revision:
| Evidence | Artifact ID | SHA256 |
|---|---:|---|
| R1 module bridge | 16260436870 | f61662c9d519b49d1404a022e37214acdb010b3e6df118acb9974e527ac076ef |
| V18 R2 | 16240877050 | 708763acff9993b6e5f5e6d6ab91dd4e8204266bcc9ba95c6783298a50f6c2b6 |
| V19 raw Part II | 16257407694 | 798ad81dcd8d4a7c3bfea3d9d80970a4f4e75640c6e7cc9298108cd9e7f18489 |
| V19 transfer | 16258872479 | b80b64d4b92282fa53625df96340796fc54a25d37e89100a8d57caee7e127585 |

Cross-checked R1 additive correlation, the five dual-method support markers and shared-geography loss of support, original regional R3/R4 CSV values and raw/transfer rows. References for convergence, rapid Cirsium radiations, standing genetic variation, hypervolume inference and selection measurement checked against publisher/PubMed records by DOI. Figures are SVG draft effect panels, not full-layout visual-QA-approved submission figures; actual phenotypic point clouds/photographs and Figure 1 map are not reconstructed from aggregate values. Original confidential Word manuscript remains unavailable in this repository, so no claim of synchronization of its full text, figure numbering, references or production formatting. Reconcile the measurement and sampling methods with the author's private manuscript, and retain all negative sensitivity results. No manuscript submission, release, main merge or additional fit was performed.

The scientific decision is intentionally asymmetric: R1 and R2 use the adopted whole-range and hierarchical observation-level evidence; R3 and R4 retain the V14.3 matched regional evidence with raw sensitivity and explicit failed transfer. This is a proposed author-review manuscript route rather than retrospective selection for significance or a new independent confirmatory study. No further exploratory model search.
