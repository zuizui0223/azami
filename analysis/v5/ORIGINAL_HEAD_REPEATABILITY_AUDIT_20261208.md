# Head-level recovery and nested association audit (2026-12-08)

## Source validation

Using the same private Drive manifest as ORIGINAL_PHOTO_REPEATABILITY_AUDIT_20261208.md, downloaded parts 00–08 in addition to 09–11/19, verified their raw SHA-256 digests and reconstructed only the required ZIP ranges. Full head CSV member (2,562,300,880 uncompressed bytes) streamed to EOF with CRC verification. All 1,255,791 annotation units unique, 637,745 photo IDs, 406,582 observations. The full original ZIP was not reconstructed/hashed (parts 12–18 not needed). No raw records or identifiers exported to GitHub.

Exact reaggregation by observation of usable finite values compared against the byte-verified observation-level table (SHA-256 b49a093c849928c456d6747ec51772b5a6b78debb2ae5eb5dbe2a91b08f66dd7):
- Angle: 863,191 usable heads; 317,900 observations finite medians; all 406,582 counts/missingness and all finite medians matched within 1e-9; max difference 2.84e-14.
- Chroma: 1,053,623 usable heads; 347,608 finite medians; counts/missingness and medians all matched; max difference 1.42e-14.
- Outline: 952,578 usable heads; 327,755 finite medians; counts/missingness and medians all matched; max difference 4.44e-16.

Common same-head cohort: 757,182 complete usable heads, 417,007 photographs, 290,581 observations, 281 source-assigned taxon names. Multiple complete heads per photo: 530,359 heads, 190,184 photos, 154,440 observations, 247 taxa. Common support of at least two complete heads per photo and at least two such photos per observation: 181,542 heads, 63,551 photos, 27,807 observations, 189 taxa. These are historical all-range measurement-source cohorts; exact S1/S2 native/introduced membership, accepted names, and climate covariates have NOT yet been linked.

## Diagnostic estimands

Equal head weight within photo, equal photo weight within observation, equal observation weight within source taxon, equal taxon primary. Observation-weighted sensitivity retained. Same-head, distinct-head same-photo, and distinct-photo same-observation cross-products computed on the SAME support (last cohort) and divided by the same within-taxon marginal SDs. Distinct pairs use exact without-replacement moments (m*mean(x)*mean(y)-mean(x*y))/(m-1). The photo pair cross-products use the head means of distinct photos. All covariance components were checked to sum exactly: head-within-photo + photo-within-observation + observation-within-taxon. 999 source-taxon cluster resamples, conditional on sampled records, not spatial or photographer-adjusted inference. Descriptive source diagnostic, not a new climate model. Different photographed heads are not repeat measurements of the same known flower.

### Primary equal-taxon correlations (pointwise 95% source-taxon bootstrap intervals)

Common repeated-head/repeated-photo support:
| Trait pair | Same head | Distinct heads, same photo | Distinct photos, same observation |
|---|---|---|---|
| angle–chroma | -.015630 | -.029744 | +.004439 |
| angle–outline | -.144482 [-.188224,-.097200] | -.063659 [-.103128,-.024105] | +.006321 [-.020593,.032724] |
| chroma–outline | -.004957 | +.038763 | +.000326 |

Angle–outline paired contrast same head minus distinct head -.080824 [-.134127,-.021738]; distinct head same photo minus distinct photo -.069980 [-.119123,-.019521]. Observation-weighted sensitivity: -.170734 -> -.039302 -> -.033284; same-head minus distinct-head -.131432 [-.161590,-.107592]; distinct-head same-photo minus distinct-photo -.006017 [-.028572,.000254]. Thus strong head-specific association is robust to weighting, the additional shared-photo component is weighting-dependent. Angle–chroma same-head minus distinct-head +.014113 [-.023991,.055177]; chroma–outline -.043719 [-.080608,-.007631]. Do not promote the latter contrasts to a new hypothesis family.

Same-trait distinct head within photo / distinct photo correlations: angle .073711/.019231, chroma .387936/.224832, outline .074233/-.022280. Observation-weighted .151120/.114781, .461293/.386307, .075130/.057339. This corroborates stronger colour persistence than orientation/outline in the observed photographs; not instrument-calibration reliability.

### All complete-head variance decomposition, equal-taxon (% of total)

| Trait | Among heads within photo | Among photos within observation | Among observations within taxon | Among taxa |
|---|---:|---:|---:|---:|
| Angle | 15.02 | 19.35 | 46.54 | 19.09 |
| Chroma | 6.79 | 10.62 | 49.09 | 33.51 |
| Outline | 18.01 | 20.54 | 48.55 | 12.90 |

These are variance components of visible measurements under nested observational weights, not biological versus measurement error separation. Small source-taxon sample sizes may induce downward bias in within-taxon cross-pair correlations; both weightings retained.

## Consequence for project

Treat orientation and outline as strongly view/head-dependent visible phenotypes; their negative same-head association must not be called evidence of functional or genetic integration. Chroma can anchor sensitivity comparisons, but lightness/illumination and selection of photographed phenotypes remain important. Next fixed task is a linkage of the recovered head/photo data to the authenticated observation-level S1/S2 climate/range cohort in an authorized private environment, followed by like-for-like comparison of common observations and trait-specific reliability; no new hypothesis fishing. Do not conflate all-range measurements with the current native cohort. No changes to main, V14.3, or existing numerical analyses. 204 aggregate rows exported as azami_head_repeatability_audit.csv; earlier 180-row photo audit retained.