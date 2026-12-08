# Current S1/S2-linked head and photo audit — 2026-12-08 JST

## Authorized source reconstruction and exact cohort-count gates

Reused owner-private Drive original metadata archive artifact-8066010557-figure1-metadata.zip (actual byte SHA256 2f216652602a0b3c42b64780d9b31a3ecb2e7fc1300b28b303e8c369b31884ae), original authority artifact 12244160272 (actual SHA256 ec0e3b67c2fb81d4d1dd8a9215585e4523abcbf8085959854ec80dc826a56ca1; embedded native_sources_350.json SHA256 a5bf23efffbf8e8f9459d5c3391a0136adcedd8f9dbff0117caa969ab545c2bd), and original measurement table SHA256 b49a093c849928c456d6747ec51772b5a6b78debb2ae5eb5dbe2a91b08f66dd7. Original metadata and authority ZIP CRCs passed. Local authorized analysis; no plaintext row data, observer/photo identifiers, coordinates, or downloaded archives committed or publicly exported.

Reimplemented the exact WCVP/TDWG/wild-coordinate/native and explicitly introduced classification logic from analysis/v4/native_range_status.py (blob becb56f544991e66156130d0998aad3df97e6ad6) and native_introduced_opportunity.py. Checked 1,122,854 unique photo links / 665,115 observations; 313,350 native / 534,186 photo links / 306 accepted keys; 217,104 native observations with original archived measurements; 297,622 wild focal native/introduced source observations. No trait-based range determination.

Three-trait finite medians, positive domain usable-head counts and angle [0,180] gate before climate completeness: native S1 157,822/242 accepted keys; CA native/introduced 45,875/40,577; CV native/introduced 30,560/44,077. All exactly match the frozen joint-eligible cohorts, with the pre-climate screen a superset under the existing gate. This supports membership reconstruction from identical sources and counts; no direct comparison of all observation IDs against a separately decrypted S1/S2 climate table, no reconstruction of actual climate values or analogue/novel labels. Do not claim a new climate-associated result.

Combined unique observations 242,476 (S1 and native focal subsets overlap). Original head member streamed to EOF, CRC checked, 1,255,791 source rows; 907,370 heads link to these observations. Original source taxon names agree; all three observation-level usable-head counts and medians reproduce within 1e-9. 629,954 heads in 238,459 observations are individually complete for all three measurements. Local save initially failed because Parquet engine was absent; changed serialization to private pickle, reran successfully. Head extraction emitted successful CRC/count/median and save diagnostics before its tool timeout; subsequent independent reload verified 907,370 rows and 242,476 observations. Nested-moment first run stopped on array indexing; fixed the 1D/2D product function and completed. No data/model changes for those repairs.

## Coverage and representation audit

| Scope | Original observations | Same-head complete observations | Complete heads | Complete-head photos | Repeated head-and-photo observations |
|---|---:|---:|---:|---:|---:|
| S1 native | 157822 | 155209 | 395257 | 224051 | 14077 |
| CA native | 45875 | 45428 | 138315 | 61726 | 5171 |
| CA introduced | 40577 | 40177 | 128214 | 55983 | 5101 |
| CV native | 30560 | 29909 | 73607 | 41662 | 2765 |
| CV introduced | 44077 | 43073 | 106483 | 61044 | 4093 |

S1 same-head support retains all 242 accepted keys; 98.3443% of original joint observations. Repeated support (at least two individually complete heads in each of at least two photos) has 90,715 heads, 32,182 photos, 14,077 observations, 162 accepted taxa, 7,711 observers. This restricted support is only 8.92% of original S1; not representative by construction.

On the identical 155,209 supported native observations, equal-taxon comparison between original domain-wise observation medians and medians of the same-head complete set: Pearson correlations angle .947581, chroma .950312, outline .917803; mean absolute differences .111963/.134046/.171116 in fixed native original-median SD units. CA native/introduced correlations (angle/chroma/outline) .971276/.958510/.937796 and .966964/.958749/.928141; CV .948544/.933488/.916307 and .948349/.927267/.914727. These are representation sensitivities, not physical accuracy or proof that ecological coefficients are unchanged.

## Nested covariance audit

Fixed native original-median z scales; heads equal within photos, photos equal within observations. Observation-equal, accepted-taxon-equal, and observer-equal within accepted taxon then taxon-equal weights. Exact nested covariance identity; common repeated support across same-head, distinct-head same-photo and distinct-photo same-observation. Ordered distinct pairs computed algebraically from moments, using common marginal SDs after within-taxon centering. 999 taxon-cluster resamples for multi-taxon native, 999 geographic 20-degree block resamples for focal single-species ranges; original weights fixed. Pointwise intervals, no multiplicity correction, no direct test of species/range differences. Native taxon intervals do not simultaneously model section and spatial dependence. Observer weighting is not observer-disjoint validation.

Angle–outline correlations on common repeated support, equal taxon (equal observations for single species):
| Scope | Same head | Distinct head same photo | Distinct photo same observation |
|---|---:|---:|---:|
| S1 native | -.124883 | -.053926 | +.001327 |
| CA native | -.162842 | -.039447 | -.036262 |
| CA introduced | -.127400 | -.033128 | -.028275 |
| CV native | -.208913 | -.023405 | -.027302 |
| CV introduced | -.202004 | -.026172 | -.039064 |

S1 same-head minus distinct-head -.070957 [-.132249,-.007076]; distinct-head same-photo minus distinct-photo -.055253 [-.109845,-.004086]. Observer-equal within taxon sensitivity -.070011 [-.132240,-.004540] and -.057185 [-.115037,-.004851]. All four focal range same-head minus distinct-head contrasts negative with their pointwise spatial-block intervals excluding zero; observer-equal sensitivity likewise. Focal distinct-head vs distinct-photo contrasts all include zero. Across-photo same-trait correlations S1 equal taxon angle .019465 [-.031809,.067256], chroma .245080 [.176888,.307204], outline -.026555 [-.065107,.010816]; observer-equal .016774/.240732/-.027146. Focal across-photo chroma correlations CA native .431364, introduced .391355; CV native .416510, introduced .365175. No direct test of range changes.

All native complete heads equal-taxon variance fractions (head-within-photo / photo-within-observation / observation-within-taxon / among-taxa): angle .159480/.193435/.483647/.163438; chroma .069281/.104347/.474806/.351566; outline .177166/.197047/.486277/.139511. Same-head association may be biological, projection-related, or both; no repeated identified individual or calibrated true trait. Different heads may be different developmental stages or plants. Angle/outline association is not sufficient evidence of biological trait integration.

## Outputs and next gate

Locally verified 1260 finite aggregate estimates with 999 valid resamples each, 10 coverage rows, 45 median-comparison rows. Files azami_linked_nested_trait_audit.csv, azami_linked_head_coverage.csv, azami_linked_median_comparison.csv. No private rows exported. Next: recover actual authenticated climate values or perform an authorized private join in the existing protected analysis environment. Then compare same-head versus original observation summaries on identical climate cohorts, carry section and spatial dependence, and audit marginal predictive calibration before constrained joint climate effects. Do not assume actual climate membership labels from range status, choose favourable signs, or promote diagnostic covariance into genetic/functional integration. Main, V14.3, all previous analyses unchanged.
