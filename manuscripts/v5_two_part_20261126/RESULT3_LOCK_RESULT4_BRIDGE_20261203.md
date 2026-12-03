# Part II — Result 3 fixed; Result 4 follows from shared-space composition

Author direction, 2026-12-03: fix Result 3 at the verified geometry and observed-cell membership checkpoint. Organize Result 4 as a question that follows from that result, not a search for additional climate drivers of 13 cells or more significance. This is a revision-branch narrative and analysis decision lock; original V14.3 manuscript and main remain unchanged.

## Locked Result 3: climate occupancy and phenotypic support

All estimates below are retained exactly, with their distinct denominators and inference scopes. CA = C. arvense, CV = C. vulgare.

| Endpoint | CA | CV |
|---|---:|---:|
| Background-corrected introduced occupancy mass outside native PCA-env core95 | .188 | .440 |
| Raw 5D Gaussian introduced/native climate volume ratio, 97.5% geographic-block interval | .911608 [.493580,1.707838] | 2.158066 [1.072585,3.466215] |
| 3D native vs core95 novel-climate trait intersection / novel-side estimated volume, 97.5% interval | .983080 [.933868,.991435] | .815296 [.731371,.919933] |
| Original Figure 4 core95 novel-climate cell medians inside both estimated trait HDRs | 30/30 | 177/190 |
| Novel-only observed core95 cell medians | 0/30 | 13/190 |
| Observed trait-familiar proportion among raw-Gaussian climate-exterior cells, reconstructed R native density boundary | 90/93 | 445/473 |
| Geographically separated native references, same conditional fraction, 32 fixed draws | 5689/5916 | 19240/20645 |
| Region-centered continuous Gaussian density-rarity rank association | .061582 | .151288 |
| Holm-2 P for rank association | .455 | .010 |

Original full 1-degree cell cohorts: native 1366/1113; introduced 860/1139. Both species retain majority geometric sharing (predeclared 0.5 criterion); only CV has supported raw occupied climate-volume expansion. No direct species contrast. Raw Gaussian and background-corrected PCA-env climate definitions are not interchangeable. The 32-split fractions are pooled cell-draws, not independent cells. The R primary point estimates were exactly replayed; direct membership uses retained-density boundaries as numerical proxies, not exact stochastic-set point inclusion. Both procedures identify the same 220 original core95 novel-climate cells by trait membership. Keep all earlier equal-n, alternate-definition and kNN sensitivities; no refitting, relabeling, threshold/axis search, or replacement of Result 3 estimates.

Controlling sources: [original trait inference](PART2_DIRECT_TRAIT_HYPERVOLUME_RESULTS_20261201.md); [Gaussian bridge and exact replay](PART2_GAUSSIAN_MEMBERSHIP_RESULTS_20261203.md); [core95 observed profile](PART2_CORE95_BOUNDARY_PROFILE_RESULTS_20261203.md).

**Result 3 interpretation:** New climatic occupancy coexists with substantial sharing of contemporary native phenotypic support. Spatially extensive occupation need not entail wholesale replacement of the observed trait repertoire. This is not a finding of equivalence of distributions, genetic ancestry, or historical selection.

## Result 4: the composition question motivated by Result 3

**Question:** When novel-climate occupation occurs predominantly within the observed native phenotypic repertoire, does the representation of phenotypes within that repertoire differ? Which trait values are depleted or enriched?

Geometry describes support, whereas frequency describes the allocation of observations within that support. Overlap alone does not constrain conditional frequency to be the same. A test of redistribution is the necessary next step. Do not infer a causal pathway from two observational contrasts or treat sampled native plants as ancestors.

### 4a. Frequency comparison in the original matched design

Preserve the established geographical novelty comparison: 30 CA pairs/9 regions, 146 CV pairs/14 regions, exact PCA-env core95 classification used in Figure 4, original observation eligibility and equal-cell weighting, native joint quintile-bin and observed-extrema support. This is the primary ecological comparison for Result 4. Native-vs-introduced climate-matched comparison (457/338 pairs) is the same-climate background comparison, not a direct contrast with novel climate and not an experimental control. Keep it as a compact baseline panel or SI rather than the narrative climax. Do not subtract the two effects or claim differences based on significance.

Retain observed marginal distributions and the original conditional three-trait relative-frequency model with profiled pair intercepts:
log relative frequency = sum_j(b_j z_j + c_j z_j^2), referenced to native medians, other traits held fixed for single-axis curves. This is an observational density-ratio representation, not an individual fitness model; no interaction terms or joint high-angle/high-chroma enrichment are established by those marginal/conditional curves.

| Species | Trait | b | c | Original Holm-24 for c |
|---|---|---:|---:|---:|
| CA | Chroma | .305947 | -.174406 | 1 |
| CA | Angle | -.330475 | .010560 | 1 |
| CA | Outline | .656272 | -.311833 | 1 |
| CV | Chroma | .456362 | -.165495 | .02636719 |
| CV | Angle | .003420 | .175251 | .07299805 |
| CV | Outline | -.072591 | .017357 | 1 |

CV chroma b Holm-24=.11279; the concave curve peak C*=48.97 is descriptive and the alternative density-surplus definition fails to reproduce its negative curvature. CV angle convexity and SD increase (+10.4% observation-weighted, +21.3% cell medians) remain exploratory after broader adjustment. CA and CV low-chroma fractions 18.44→11.35%, 20.26→10.87%, original Holm-2=.02344/.00684; scoped post-scan Holm-12 supports CV only (.04102). All broad 144-scan corrected tests were unsupported. Keep their provenance, not a post-hoc choice of significance family. No claim of a proven directional, stabilizing or disruptive selection gradient, an established interspecific difference, or selection of correlated trait combinations.

### 4b. Direct bridge: does the frequency contrast remain inside the shared support?

Use the already completed fixed-pair decomposition, not a new search. Both endpoints' 1-degree trait medians lie within the frozen native Gaussian support in 27/30 CA and 130/146 CV pairs; matched-pair membership agrees across both Gaussian boundary implementations. Preserve original record-level joint-bin support within those pairs; this is NOT proof that every measured head is inside the native cell-median Gaussian support.

| Species | Whole matched contrast, low chroma | Both-inside contrast | Pointwise conditional 95% interval of difference |
|---|---|---|---|
| CA | 18.44→11.35% | 20.48→11.99% | -31.56 to -2.68 pp |
| CV | 20.26→10.87% | 20.20→10.68% | -13.61 to -3.09 pp |

CV net frequency decline: -9.3897 pp, of which -8.4787 pp comes from both-inside pairs and -.9111 pp from any-outside pairs. Contribution 90.30%, pair share 89.04%; persistence, not preferential enrichment beyond opportunity. All intervals are conditional descriptive sensitivities, no new P-values. CA outside subgroup too sparse. This is the key logical bridge from Result 3 to Result 4.

### 4c. Characterize the small outside component descriptively

CV 13 vs 177 original core95 cells: mean chroma 50.90 vs 31.63, image angle 100.96 vs 62.58 degrees, outline ratio 1.032 vs 1.008. Explain the apparent extension in Figure 4 with actual observed phenotype profiles. Keep in a compact description alongside Result 3/4 or in SI, never the central mechanism study. Because traits define the groups, differences are not independent tests; 10/13 upper chroma and 9/13 upper angle are separate marginal counts, not a verified joint trait syndrome. No new climate-driver search in this small group.

## Interpretation and remaining decision

Strongest evidence chain: (i) majority shared support, (ii) measured relative frequency differences, particularly depletion of low-chroma types, (iii) persistence in native-supported matched cells. The observations are consistent with the phenotypic predictions of adaptation from pre-existing variation, but do not distinguish selection from plasticity, source composition, founder effects, ecological sorting or measurement. Previous existing-bin preference null tests were unsupported; retain them. Directional/stabilizing/disruptive selection analogies belong to Discussion, not named inferred selection regimes in Results.

Proposed title Result 4: **Phenotypic redistribution within the shared trait repertoire**. Result 3-to-4 transition: "Because most trait combinations observed in novel climates fell within estimated native trait support, we next asked whether the frequencies of these familiar phenotypes differed between analogous and novel climates." Use the same core95 definition for this bridge and label the raw-Gaussian rarity analysis separately.

Figure 4: freeze current climate and trait geometry; add the verified observed membership proportions and novelty correlation without replacing original results. Figure 5: observed distributions and conditional ratio curves for both species and all three traits, with low-tail and both-inside sensitivity summaries; climate-matched baseline compact or SI. Distinguish density-ratio from marginal probabilities. No figure or manuscript binary changes yet.

One remaining narrowly scoped optional diagnostic, if needed for the final figure: evaluate the already fixed six-term relative-frequency curve on the unchanged 27/130 both-inside pairs with the exact original scale/eligibility and numerical gates, solely as a conditional effect-size sensitivity to Figure 4's shared support. Report all coefficients, all failed fits, and pointwise uncertainty; do not promote subset P-values or reselect models. Especially CA support is limited. Existing direct tail decomposition is already sufficient to connect the principal findings; do not make the paper contingent on a new positive result. Joint frequency changes cannot be claimed unless directly estimated with adequate support. No new analysis executed in this lock.

## Author hypothesis refined

The adaptive value of a pre-existing phenotype can depend on environment: a phenotype that is neutral or relatively disfavored in native conditions may become advantageous in novel introduced conditions. Selection on such pre-existing heritable variation predicts changes in phenotype representation without necessarily requiring phenotypic novelty. We evaluate observational consistency with the predicted distribution patterns, not adaptive value or selection itself. Native neutrality is not inferred from low frequency. Relative density curves provide a phenotype-level analogy to selection shapes, not fitness estimates. The exact curve sensitivity has been initiated with all choices fixed in [RESULT4_SHARED_SUPPORT_CURVE_DESIGN_20261203.md](RESULT4_SHARED_SUPPORT_CURVE_DESIGN_20261203.md); [run 47015174482](https://github.com/zuizui0223/azami/actions/runs/47015174482). Result 3 remains unchanged. No new subset p-values and no revision of original claims before the replay gates pass.

## Completed native-support curve sensitivity

Run 47015174482 succeeded and all 24 coefficient rows, 1212 curve rows, original full-fit values and local support checks have been verified. CV inside-only chroma b=.447242, c=-.209025; angle b=-.061515, c=.125946, whose pointwise interval includes zero. CA local curve support is sparse. See [audited results and revised interpretation](RESULT4_SHARED_SUPPORT_CURVE_RESULTS_20261203.md). The subset is descriptive, with no new p-values. Result 3 remains fixed. The data support redistribution within the observed native repertoire, not identification of natural selection or native neutrality.

## Final joint-test checkpoint

[Completed continuous-model hierarchy](RESULT4_HIERARCHICAL_TEST_RESULTS_20261203.md): all original coefficients and P-values replayed exactly, all 16 tests estimated. Core95 CV omnibus Holm4=.195801; chroma block Holm12=.017578, angle=.106079. Alternative-definition CV chroma block Holm12=.289490. No hierarchical gate passes. Chroma is an exploratory candidate only, not a confirmed localization of a global change. Keep original corrected focal contrasts and native-support sensitivity with their limitations. Result 3 unchanged; no further test-family switching.

## Current streamlined workflow

[Minimal inference contract and completed audit](PART2_MINIMAL_INFERENCE_WORKFLOW_20261203.md) now defines the necessary analyses for Results 3–4. No further hypothesis testing or manuscript/figure change. Original Result 3 frozen; Result 4 trait-specific Holm12 with original coefficient Holm24 and shared-support descriptive sensitivity. The previously failed omnibus hierarchy is retained in the historical ledger/SI, not an independent main biological prediction or a newly passed gate. Broad-scan null and alternative-definition sensitivity remain visible. Run 47045567790 verified all eight aggregate archives; artifact 15690283436; new tests=0.
