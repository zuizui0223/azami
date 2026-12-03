# Part II — minimal hypothesis-driven inference workflow (2026-12-03)

**Author decision:** refine only the analyses necessary for Results 3 and 4; do not redesign poster or manuscript now. Keep Result 3 locked, remove the six-coefficient omnibus from the main scientific question, retain all historical tests and their decisions. This is a post-result organization/analysis lock, not new preregistration, independent confirmation, a new hypothesis test, or a change to the previously failed hierarchical gate.

## 1. Biological hypothesis and observable predictions

**Environment-dependent redistribution of standing phenotypic variation.** A pre-existing heritable variant could be neutral or relatively disadvantaged in native environments but have a different relative fitness in novel introduced conditions. Selection on existing variation could then change phenotype frequencies without necessarily creating new phenotypes. Contemporary native photographs are a reference repertoire, not the founders or ancestral population. Heritability, native neutrality, fitness, historical change, and mutation origin are not observed. Ecological fitting/sorting, plasticity, founder/source composition and measurement remain alternative explanations.

Two observable predictions:
- P3 (repertoire): unfamiliar climatic occupancy can coexist with extensive representation of the contemporary native trait repertoire.
- P4 (composition): within that repertoire, the representation of particular trait values can differ between analogous and novel climates.

A positive climate–trait rarity association is a separate diagnostic of coupling, not a necessary prediction of redistribution (redistribution may remain within familiar support). Neither occupancy nor frequency alone establishes adaptation; their conjunction is observational consistency with the hypothesis.

## 2. Result 3 — retain exact original estimands, three inferential families

| ID | Question and estimand | Reference / comparison | Null or decision | Geographic dependence and correction |
|---|---|---|---|---|
| 3A | Is the occupied climatic extent different? Five-dimensional raw Gaussian volume ratio V_intro/V_native | Original 1° complete three-trait cell medians; fixed native scaling, h=.5, 95% content | Reference ratio 1; original 97.5% percentile interval excludes 1; expansion only if lower bound >1 | Original 199 geographic-block resamples with shared endpoint blocks drawn jointly; two species in the original interval family |
| 3B | Is most of the novel-climate estimated trait space familiar? Intersection(native, novel)/V_novel, in three dimensions | Original PCA-env native core95 exterior cells (30 CA,190 CV) vs native (1366 CA,1113 CV); original Gaussian fits | Original majority reference .5; lower 97.5% bound >.5 | Original 199 geographic-block resamples; two-species endpoint family |
| 3C | Is greater climatic rarity associated with greater phenotype rarity? Region-centered rank correlation of Gaussian density-rarity scores | Same original raw-climate and trait observations, 32 geographic native-reference splits (256 train/128 heldout) | H0 region-centered rank association=0; two-sided original score-sign test; positive association only if positive rho and adjusted P<.05 | Original 20° block scores, 999 random flips plus observed, Holm2 across species; conditional exploratory inference |

Keep the background-corrected PCA-env occupation mass outside native core95 (18.8/44.0%) as the descriptive climate-occupation comparison and the fixed climate group assignment for R4. It is density mass, not volume or fraction of records. Raw five-dimensional climate HDR and PCA-env background-corrected climate core are different estimands.

Direct membership bridge (descriptive, not an additional binomial test): classify actual core95 novel-climate cell medians using the reconstructed original R density cutoff and independent Gaussian cutoff. Shared memberships 30/30 and 177/190, with exact agreement for the same 220 cells. Report the separate raw-Gaussian exterior-cell conditional membership (90/93 and 445/473) and geographically heldout reference sensitivity (5689/5916 and 19240/20645 pooled introduced cell-draws) as such; never substitute denominators or treat 32 repeated draws as independent observations. Equal-n/heldout/kNN benchmarks stay in SI. The original R geometry was replayed exactly; membership is a density-boundary approximation, not exact inclusion of a stochastic point cloud. No new test that novel-only volume is significantly larger than zero; finite reference coverage matters.

Frozen numerical inference: CA/CV climate ratios .911608 [ .493580,1.707838] / 2.158066 [1.072585,3.466215]; shared fractions .983080 [.933868,.991435] / .815296 [.731371,.919933]; rho .061582/.151288, Holm2=.455/.010. No direct species contrast.

## 3. Result 4 — trait-specific relative representation, not an omnibus gate

**Use only the original within-introduced geographically matched comparison as the main ecological test.** Core95 analogous vs novel: CA 30 pairs, 9 regions (813/167 eligible records); CV 146 pairs,14 regions (2188/2071 eligible records). Original matching is location-only within 20° blocks, without replacement. Fix original joint observed-extrema/quintile-bin eligibility, each cell's total weight one, native median and SD, pair intercepts and all three trait predictors. The alternative density-surplus definition retains its previously fixed cohorts (183/316 pairs) as a sensitivity, not an interchangeable threshold.

### 4A. Which trait is associated with differential representation?

One model, not six unrelated distribution metrics:
log relative density ratio = pair intercept + sum_j (b_j z_j + c_j z_j^2).
For each trait j, H0: b_j=c_j=0 conditional on the other two traits. Use the already completed constrained-model efficient-score regional sign enumeration (approximate under the partial null). Keep the existing Holm-12 family exactly: two species x three traits x two definitions. Do not recompute Holm-6 or narrower chroma-only P values as a replacement. Report all three trait results for both species; density-surplus results show definition sensitivity. The additive model evaluates trait-specific associations, not unmodeled interactions or arbitrary changes in covariance.

The completed exploratory trait block under core95 is CA chroma/angle/outline 1/.234375/1; CV .017578/.106079/1. Alternative CV chroma .289490. The prior omnibus hierarchy remains recorded as failed (Holm-4 CA .316406, CV .195801). The new organization is not a claim that the old hierarchy passed, nor a new confirmatory localization. There is no new gating test or data-dependent family choice; the existing separate trait-family evidence is descriptive/exploratory in the current manuscript. All past omnibus tests remain available in SI/audit.

### 4B. What form does the association take?

From the same original model use b and c estimates, pointwise 95% regional-sandwich intervals, original Holm-24 coefficient results (two species x three traits x two terms x two definitions), and the archived 101-point native q05–q95 plotting grid. Plot the fixed-bandwidth .25 native-SD equal-cell marginal KDE and conditional ratio exp(b*z+c*z^2), anchored to one at native median with other traits held at their references. Do not mistake a marginal density ratio for the conditional curve. Show local support flags; CA chroma has no grid points meeting the fixed effective-cell/region display gate, despite an estimable pooled fit. Use no extrapolated peaks or visually fitted curves outside the observed plotting grid.

The linear term is local tilt at the reference; quadratic term describes curvature of log relative representation. Negative curvature with positive tilt is compatible with a shifted optimum under restrictive selection-only assumptions, not proof of two selection mechanisms; positive curvature is compatible with relative enrichment of extremes, not proof of disruptive selection. Under core95 CV chroma b=.456362 (Holm24=.112793), c=-.165495 (Holm24=.026367); alternate c=.039265 (Holm24=1). All other original coefficient tests fail full adjustment. No new P values for maxima, derivative, or comparing shape across traits/species.

One direct interpretable effect-size summary: fraction below the fixed native q20. Retain all twelve original lower/upper-tail endpoints and their Holm-12 values in SI; report the CV reduction 20.26→10.87% (Holm12=.041016) and CA 18.44→11.35% (.234375) as exploratory checks of the distributional interpretation. This family was fixed after a broader scan, not independent confirmation. The older 2-species chroma-only correction is history, not a substitute. No general significant increase of high chroma; no supported angle or outline change. The 144-test distribution scan remains a documented negative sensitivity, not a new step in the streamlined workflow.

### 4C. Does the observed association depend on the novel-only component?

Use the original paired cells only; keep those whose two 1° cell medians both lie within the exact pinned native Gaussian trait density boundary from R3 (27/30 CA,130/146 CV), with agreement between the two numerical boundary implementations. No rematching, reclassification, refitting of the boundary, or change to native scales or record eligibility. Retain the already completed all-pairs/both-inside refits and marginal frequency decomposition. This is a conditional descriptive sensitivity, not a hypothesis test; phenotype-conditioned subgroup selection prevents treating it as independent confirmatory inference. It does not imply every individual record is in the cell-median HDR.

CV low chroma 20.20→10.68%; conditional b=.447242 and c=-.209025 (pointwise 95% interval -.347514,-.070535); CA low chroma 20.48→11.99%. Thus the observed CV pattern is not solely due to rare outside-HDR cells. No preferential-use claim: 90.30% of net CV decline from 89.04% of pairs; previous existing-bin preference null unsupported. The 13 outside-HDR CV cell profile is descriptive only; no climate-driver test of these 13 cells.

## 4. Minimal execution and reporting contract

Main inferential inputs are three R3 families (original two-species intervals for climate ratio and trait sharing; Holm2 rarity association), and the existing R4 trait-block Holm12 family. Coefficient Holm24 estimates and marginal tail Holm12 are supporting shape/effect-size evidence, not separate confirmation of the same claim. Distinct families retain their original correction and scope; there is no asserted single familywise error guarantee over all historical tests. No further fit or test is required for the current observational claims. A new conditional selection mechanism, trait-interaction test, independent replication, or direct fitness study would be a different study and must not be added to obtain significance.

Aggregate-only workflow verifies pinned already-completed archives, original geometry/interval consistency, observed membership counts and denominators, all existing Holm calculations, exact R4 cohort/scale/curve continuity, and the unchanged shared-support subsetting. Emits R3 table, all R4 trait test/shape table, paired sensitivity table, exact plotting-grid aggregate data, and receipt; no raw data restoration, additional tests, or additional hypothesis-search iterations. All existing broader tests, gate failure and negative controls remain auditable in the source records. No manuscript, figure, main branch or public data release changed.

### Supplementary only, not rerun by the minimal workflow
- Climate-matched native/introduced width comparison (457/338 pairs; CV +14.47%, expanded six-endpoint 99.17% interval -.960,12.615). This is a separate question; not a prediction of the redistribution hypothesis.
- Omnibus six-feature and historical binned omnibus; previously failed hierarchical gate; all 144 broad distribution tests; no deletion of evidence or narrowing of historical correction families.
- Angle distribution sensitivity, outline, original rare-cell profiles, alternative novelty, equal-n/heldout/kNN, water mechanisms and failed native-transport models.
- Prior existing-bin preference comparison with its negative result.

**Final claim boundary:** result 3 supports extensive contemporary native-observed trait-space sharing and a positive climate–trait rarity association for CV. Result 4 identifies exploratory trait-specific CV chroma redistribution under the core95 definition, persistent in native-supported cell pairs, but not a confirmed global distribution shift, preferential standing-variation use, a particular selection regime, or causal adaptation. Report the alternative-definition and failed-hierarchy limitations in the article/SI.

Sources: [Result 3 lock](RESULT3_LOCK_RESULT4_BRIDGE_20261203.md), [Gaussian membership](PART2_GAUSSIAN_MEMBERSHIP_RESULTS_20261203.md), [joint tests](RESULT4_HIERARCHICAL_TEST_RESULTS_20261203.md), [curve sensitivity](RESULT4_SHARED_SUPPORT_CURVE_RESULTS_20261203.md), [focused tail tests](PART2_HYPERVOLUME_TO_REDISTRIBUTION_20261203.md), [comprehensive scan](PART2_UNIFIED_DISTRIBUTION_RESULTS_20261203.md). The previously frozen original results and all decisions remain intact.

## Execution record

Aggregate-only verifier [v143_part2_minimal_inference.py](../../analysis/v5/v143_part2_minimal_inference.py), workflow [v143-part2-minimal-inference.yml](../../.github/workflows/v143-part2-minimal-inference.yml), run [47045567790](https://github.com/zuizui0223/azami/actions/runs/47045567790), source eee53e1e021ebf32399090438f4c2269c3620fc1. Eight previously verified aggregate archives pinned by SHA-256; no protected inputs, fits or new tests. Output pending until verification succeeds.

## Completed verification

Run 47045567790, job 144044359582: success. Artifact 15690283436, 159145 bytes, SHA-256 `9f15996fb9cda898dd7bfb4da8a303b4851dc033e3ee0963c0a1ef48b1fdfe2d`; downloaded bytes and ZIP CRC verified. Receipt PART2_MINIMAL_INFERENCE_VERIFIED. All eight input archives passed hash and CRC checks. Geometry point estimates and frozen interval estimates agree; actual-cell membership counts, both numerical core95 boundary classifications and pooled-draw denominators match. Original Holm2/12/24/144 calculations and historical hierarchy failure verified, original shared-support cohort and all 1212 curve values/ratio identities checked. The output includes two R3 rows, 12 R4 trait-block rows with all 24 original coefficients, 12 tail endpoints, 12 pair-subset trait rows, 1212 aggregate plotting-grid rows, four historical omnibus results and receipt. New hypothesis tests=0; historical hierarchical discoveries=0. CV core95 chroma is the sole separately Holm12-supported trait block (.017578), not a hierarchy-confirmed result. R3 frozen. No raw records accessed by this audit. Aggregate artifacts are time-limited; preserve the author-side downloaded outputs, not a public source-data release.
