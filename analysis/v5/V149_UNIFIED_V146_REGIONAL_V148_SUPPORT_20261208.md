# V14.9 — unified V14.6 regional representation on exact V14.8 support (2026-12-08 JST)

## Author clarification and supersession
Use V14.6's regional phenotype/climate representation without separate fine/coarse primary designs, with V14.8's unified taxa and coordinate design. This supersedes the interrupted V14.9 legacy-cell bridge as the next analysis. Do not select a favorable old grain or treat V14.8's raw-point FGLS as the regional estimand. Part II and manuscript remain unchanged.

## Unified implementation and executed gates
Authenticated same-head cohort, all 80 eligible taxa (>=40 records), 153496 records, exactly V14.8's seed 20261208 and 32 x 12 real-coordinate draws, record-proportional sampling of distinct coordinates, original numerical scales and dominant-sector rules. No geographic cells in eligibility, anchor selection or regional aggregation. The historical 1-degree scale is retained only as a common numerical z reference. One shared outcome-blind geographical bandwidth: within each taxon take the median of nearest-other-anchor great-circle distances across the fixed draws, then take the median across the 80 taxa; h=32.37041991364314 km. This rule was chosen for common geographical support, not optimized for associations, and is not an estimated Matérn correlation length. Same V14.6 Gaussian weights exp(-d^2/(2h^2)), truncated at 3h; componentwise weighted medians on identical source observations and weights for the five climate and three trait variables. No inverse density weighting.

All 23 raw R1/R2 endpoints exactly replayed from V14.8 within 1e-10. 16845 distinct taxon-coordinate centers; median across taxa of median local Kish observation ESS 44.4686, source records 63, observers 42, weighted RMS distance 28.6089 km. Mean across taxa of fraction of centers with ESS <5 = .0816572. Mean multiblock fraction .1407438. ESS is not spatial effective sample size. Preserve all original R1/R2 endpoints and both signs. Own-regional climate labels and eligible pairs are primary; raw-point labels/pairs and common-group comparisons are bridges, not additional grain-specific primary models.

Mean group support per draw: within raw 69.8125, regional 60.75, common 60.75; among raw 182.75, regional 139.875, common 128.28125. Geography-matched regional within 57.6875 groups / 1176.25 analogue dyads, among 139.3125 / 2748.09375. Same eligibility thresholds, not necessarily identical resulting eligible groups after reclassification.

## Source-level dependence sensitivity
199 shared exponential observer (54301), geographic dependency block (40) and taxon multipliers. Recompute weighted medians of both climate and phenotypes with source observer/block weights; anchor geographic and taxon weights shared across overlapping supports. 16651 of 16845 centers changed in at least one refit. Fixed bandwidth, anchor list, point-estimated analogue masks/pair gates and geography matches. All 69 refit point values exactly reproduced the independent point estimates within 1e-9. Pointwise conditional 95% percentile intervals, not calibrated spatial-null tests, not multiplicity adjusted, not full covariance uncertainty. 20-degree blocks are dependency groups only. R2 uses signed within-taxon-pair centered regression and separately conditions on three spherical coordinates; raw V14.8 FGLS covariance is not transferred to nonlinear regional medians.

## R1 (all minus analogue trait distance; positive resemblance, negative differentiation)
| Scope/contrast | Estimate | Conditional 95% interval |
|---|---:|---|
| within, regional own labels, joint | .138103 | [.115565,.219752] |
| within, angle | .075018 | [.058108,.119264] |
| within, chroma | .068577 | [.053517,.113871] |
| within, outline | .067002 | [.052437,.114665] |
| within, fixed raw labels, joint | .122268 | [.100453,.200147] |
| within, geographic matched, joint | .052784 | [-.014804,.136817] |
| among, regional own labels, joint | -.047794 | [-.115236,.043395] |
| among, angle | -.017442 | [-.083856,.047857] |
| among, chroma | -.023923 | [-.095930,.043066] |
| among, outline | -.034720 | [-.097736,.050754] |
| among, fixed raw labels, joint | -.045144 | [-.093333,.054626] |
| among, geographic matched, joint | -.009267 | [-.103831,.080066] |

Raw V14.8: within .002866, among -.017148. Regional own-label versus fixed raw-label differences reflect both aggregation and eligibility/mask changes. Geography matching reduces the within estimate and interval crosses zero, so do not call climate an independently identified cause.

## R2 all 15 primary regional coefficients
| Predictor | Angle | Chroma | Outline |
|---|---|---|---|
| Annual rain | .027112 [-.104884,.144364] | -.014150 [-.096008,.116723] | .019543 [-.074174,.142519] |
| Mean temperature | -.028760 [-.185724,.150061] | -.144737 [-.302439,.047685] | .072570 [-.107026,.232396] |
| Radiation | .006032 [-.181647,.188321] | .117789 [-.066839,.253612] | -.007131 [-.196996,.174303] |
| Temperature seasonality | -.007966 [-.197050,.187921] | .020111 [-.156849,.200661] | .074563 [-.085030,.254054] |
| Precipitation seasonality | -.017708 [-.147429,.120502] | .061954 [-.088847,.271139] | -.005599 [-.141667,.166056] |

Fixed raw pairs rain-angle .021494 [-.118907,.128880], BIO15-chroma .043529 [-.097542,.245422]. Spherical-coordinate conditional rain-angle .012516 [-.144736,.143098], BIO15-chroma .040164 [-.086528,.192677]. All 15 primary and coordinate-conditional intervals include zero. V14.8 raw focal .007152/.087479; no claim of a paired significant change. One common regional target retains broad within-taxon phenotype resemblance, but does not recover the V14.6 old equal-cell focal coefficient magnitudes. Do not tune h or reintroduce fine/coarse designs to retrieve favorable results. The current target remains record-anchored, not uniform geography.

## Reproducibility
Executed local bundle azami_v149_unified_regional_results.zip, 38192 bytes, SHA256 11f924355ebcbdb5b203da1a2908d57d1996dc5e1b192748c1ab84286aadde3e, verified ZIP CRC. Includes 146 point rows, 69 refit intervals, support, receipt, exact scripts and dependency helpers, original V14.8 aggregate replay reference. No raw source records or private IDs/coordinates/keys/checkpoints. Needs the existing authenticated private inputs. The primary script is v149_unified.py (SHA256 c659123570e6a1f777e82b9cfd2b42d95ee44ae29f947f66526864142f411b5c), source-refit v149_unified_refit.py (19a5f2d689101ed94be406baa4fb28a2f771585d3bf5058eb69fcb028ee25b9a), chunk integration v149_unified_infer_chunks.py (926ad95c30717aa2030e2cf9591df3ad1c1139b29c365f1b7d43a010cfa0f037). The monolithic aggregate calculation hit the runtime limit; equivalent eight four-draw chunks were completed and summed before computing intervals, with independent point replay. No new primary ecological endpoints.