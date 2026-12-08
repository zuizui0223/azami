# V14.7 Part I: authenticated same-head single-field fit and adequacy audit (2026-12-08)

## Status
The single-component continuous-field fit and two heldout diagnostics are complete. Do not adopt this field as a validated primary analysis: spatial lengths are weakly identified, and heldout gains are mixed. No new ecological endpoints, Part II or manuscript changes. Preserve both directions of R1 and all original R2 coefficients. Do not tune spatial length to obtain positive associations.

## Source restoration
Original private Drive manifest d4777d71d752f93f22c6256eb1567e2cce827cf3, raw chunk SHA-256 verified for 00–10 and 19. Full head member CRC passed: 2,562,300,880 bytes and 1,255,791 unique annotation units. Original observation-level table verified at SHA256 b49a093c849928c456d6747ec51772b5a6b78debb2ae5eb5dbe2a91b08f66dd7. Metadata and authority archive digests match the prior audit. Native classification exactly 313350 observations, 534186 photo links, 306 accepted keys; 217104 measured; original three-trait eligible 157822/242. Encrypted climate-only handoff [run 48073249615](https://github.com/zuizui0223/azami/actions/runs/48073249615), artifact 16174185163, succeeded; verified local ordered observation-ID digest and decrypted climate-array digest. No original identifiers or plaintext measurements in the transfer. Original domain median and usable-head count replay passes within 1e-9. Joint complete 395257 heads, 224051 photos, 155209 observations/242 taxa. Fit cohort 153496/80 (>=40 observations, no cell gate). Initial head-read timeout resolved by full-member decompression followed by chunk parsing; no failed outputs retained.

## Method
Old 1-degree equal-taxon scales solely for coefficient comparison (63 taxa/7117 cells/153843 observations), not aggregation or eligibility for new fit. 419494 unique unordered near/random/within-observer pairs, 1057 strata. Single-component Matérn 3/2 chord-distance covariance, taxon-specific nonnegative spatial/observer/nugget variances, shared data-estimated length per trait. Weighted semivariance method-of-moments profile (61 fixed logarithmically spaced candidate lengths 0.1–10000 km), not likelihood or posterior. Stratum weights min(count,30), normalized by taxon; semivariance normalized by taxon observed variance. Equal taxon loss. 399 taxon-profile resamples conditional on sampled strata. Climate-blind local GP point predictions, 64 nearest records, 96 numerical sensitivity; empirical taxon mean, excludes observer offset. This is not a joint latent field posterior.

| Trait | Length km | 95% conditional taxon-profile sensitivity | Median spatial fraction | Zero spatial variance taxa /80 | Relative loss gain over no-field |
|---|---:|---:|---:|---:|---:|
| Angle | .383119 | [.100000,2.610157] | .036592 | 34 | .061190 |
| Chroma | .261016 | [.100000,5.682889] | .191764 | 19 | .117780 |
| Outline | .825404 | [.368963,2671.208697] | .047448 | 32 | .022231 |

Median taxon 64 vs 96 nearest prediction RMSE: 0/.004811/~0; not a bound on full-GP error. Estimated lengths are model-conditional and not established biological scales.

## R1/R2 original point estimates on common coordinate support
New fixed RNG 20261208, 32 draws x 12 actual distinct coordinates, probability proportional to record count by coordinate, random representative record per selected coordinate. Prior private V14.5 draw list/helpers were not recovered; not exact replay. Raw and field use identical draws, five axes, analogue masks, eligible species pairs and weighting. Mean within groups 69.8125, among pairs 182.75, among contributing taxa 63. R2 uses exact signed within-pair centered covariance identity.

| Original endpoint | Raw | Latent point prediction |
|---|---:|---:|
| R1 within joint | .002866 | .006452 |
| R1 among joint | -.017148 | -.002320 |
| R2 annual rain/angle | .007152 | -.016008 |
| R2 BIO15/chroma | .087479 | .011877 |

The local central phenotype estimates do not replicate historical regional median associations. This is not an exact refutation: support and estimands differ, and GP shrinkage reduces local variation. No significance inference; geography-matched R1, conditional R2 GLS and joint latent-field uncertainty not refit in this run.

## Heldout model adequacy (not a new ecological endpoint)
Fixed outcome-blind coordinate-group split (~20% unique coordinates) and separate fixed common 20-degree block hash. Training-only refit, >=24 train records, >=5 heldout and >=8 distinct training coordinates; max 96 heldout records/taxon. Equal-taxon MSE gain (mean-only minus field, positive is better), 399 conditional taxon resamples.

| Test | Angle | Chroma | Outline |
|---|---:|---:|---:|
| Coordinate split: 80 taxa, 4601 records | -.034387 [-.074125,-.004398] | +.035850 [.008905,.064182] | -.042972 [-.071362,-.022707] |
| Same split, observers absent from taxon's training: 2339 records | -.037939 | +.041975 | -.046270 |
| Broad block: 25 taxa, 1330 records | +.039614 [-.007844,.102434] | -.147113 [-.414864,.028695] | -.120555 [-.326077,-.002649] |

Chroma training-only length hits 10000 km in both splits; broad-block angle and outline lengths 681 and 383 km. Broad-block fit also has a narrower taxon cohort and evaluates long-distance transfer, so it does not by itself disprove local fields. The coordinate split already reveals unstable chroma scale and weak angle/outline predictive adequacy. Conditional nominal observation-level 95% coverage is not latent-field calibration. One split per design, no independent replication or unconditional inference.

## Next decision
Data source blocker resolved. Model-adequacy gate not passed. Do not finalize or continue blind bandwidth/GP tuning. Diagnose whether local latent conditional means are a defensible representation of the original regional phenotype question, and whether the covariance components are identifiable. Historical regional and kernel comparisons remain explicitly distinct targets. Joint field uncertainty and calibrated spatial inference remain pending, not performed. No new Part II work.

## Reproducibility
Local aggregate-only ZIP azami_v147_continuous_field_audit.zip (15082 bytes, SHA256 394a8311116703953816de3ec587fc33518eb140e7fc96dcdb8ff3d1c7d50917; CRC passed). Contains exact executed recovery/model/diagnostic scripts, 46 R1/R2 rows, 3 covariance-profile rows, 12 heldout rows and receipt. No private inputs, encryption keys, IDs, coordinates or model checkpoint arrays. Scripts need authorized private sources. Model scripts SHA256 0e68f15974c9ec6dbaeed21851465984c28df473bb7d6ac50c0125b4ebfcfb4b and be04f0eb32918efd0667b80d9332ebe912b5712ba320e75fa50638431e912d7c. This record is a rounded summary, not the exact aggregate CSV.
