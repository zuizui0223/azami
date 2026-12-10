# Part II scientific decision — separate repertoire sharing from repeatable redistribution
2026-12-10. Author explicitly requests scientific clarification before manuscript integration. This is an exploratory **aggregate-only** evaluation of an additional estimand, not a revision of the locked PR229 primary R3/R4 or a new raw-data fit. No changes to PR231 manuscript, original analyses, figures or main.

## Why the manuscript synthesis alone was not scientific progress
Hulme & Barrett (2013), doi:10.1111/1365-2745.12009, already compare field trait–environment relationships across ranges and separate hypotheses of environmental matching, plasticity and evolution. Cao Pinna et al. (2025), doi:10.1111/gcb.70379, compare 80 alien plant species, linking species-level intraspecific trait variability to niche dynamics. Rönnfeldt et al. (2026), doi:10.1038/s41467-025-68023-6, evaluate 1,566 introductions of 316 species, emphasizing regional context. Rechecked these three original article records in this turn. Our question should be whether shared observed floral repertoires coexist with **repeatable or destination-specific signed redistribution within the repertoire**, not another index of climate–trait overlap. The adopted PR229 R4 question was frequency redistribution; PR231's composition-accounting R4 is a different question and must not replace it without author review.

## New aggregate calculation: whole-destination profile transfer (NOT PR221 local core95 response transfer)
Source run 48451812080, artifact 16356417930 SHA256 435bce0b50c3435b1e5e98cea69d4228b39f79d867d8f95986e1921a537d269d and 16356882680 SHA256 99c1d27e4392e0bd55a66f297b8b7f00d5e33ac018f42f48d93f813b2ca36d88 actually redownloaded; both hashes match and all 14 ZIP member CRCs pass. Read signed_profiles.csv from both archives. All 1,404 rows have unique keys; the whole_introduced_minus_native subset has 756 rows (7 destinations × 3 half summaries × 36 endpoints). Checked joint sum-zero, exact marginal reconstruction, and average of observer halves equals both. Existing native q20/q80 categories, weights and destination eligibility retained.

Primary: all six multi-block destinations (CA2, CV4); sensitivity all seven, including CV one-block Pacific. For every target destination and observer half, predict the vector of signed frequency differences using the equal-destination mean of the OTHER destinations from the OPPOSITE global observer half, within the same species. The baseline predicts zero signed redistribution. Compute L0=0.5 sum |target delta|, L1=0.5 sum |target delta−donor mean delta| and gain=L0−L1. All 27 joint bins and all three separate marginal three-bin vectors reported, no endpoint filtering. Average over halves and target destinations equally. This is a signed-profile prediction error, not TV between two fitted probability densities; the donor signed vector is not asserted to yield a feasible target probability distribution. Two CA destinations permit only one donor; four CV destinations permit three donors. Shared native reference geography and quantile definitions, reused donor destinations, unknown source populations, sampling and measurement confounds remain. Observer separation is not independent introduction replication. No p values, CIs, tuning or equivalence.

| Species | Representation | Multi-block L0 | Multi-block L1 | Gain | Positive half-target gains / total | All-destination gain |
|---|---|---:|---:|---:|---:|---:|
| CA | joint27 | .124059 | .139586 | -.015527 | 1/4 | -.015527 |
| CA | angle | .045527 | .081909 | -.036382 | 1/4 | -.036382 |
| CA | chroma | .052497 | .075331 | -.022834 | 0/4 | -.022834 |
| CA | projected outline | .055520 | .043880 | +.011640 | 3/4 | +.011640 |
| CV | joint27 | .113789 | .119066 | -.005277 | 3/8 | -.017691 |
| CV | angle | .031058 | .029691 | +.001367 | 5/8 | +.003075 |
| CV | chroma | .039848 | .033144 | +.006704 | 6/8 | -.011061 |
| CV | projected outline | .050538 | .043521 | +.007017 | 5/8 | +.011919 |

All-destination CV positive half-target gain counts joint 1/10, angle 7/10, chroma 3/10, outline 7/10. The original broad six-destination low-chroma and high-outline reductions in both halves do not imply transferable entire distributions. The whole-destination joint profile prediction does not improve on zero under either support; projected-outline marginal gain is positive on average for both species, with mixed individual predictions. CV chroma gain changes sign when Pacific is included. Outline is viewpoint sensitive and this is descriptive post-hoc evidence, not a validated functional mechanism. Keep all endpoints, no selection of a positive trait as a confirmatory result.

## A/C relevance audit
Actually reopened and verified original A16363638749 SHA256 ccac0c789d45929a450bc61c9acae19c936fd1442e47b3db16981947a3472e0f and C16369150226 SHA256 ac6a6d5b601f0956d17a3cb61cfa12029a34cd22532f2f978f629e66d717d6dc, CRCs pass. In A paired_space_contrasts.csv select TDWG3, complete_weights=3, depth16; equal-region means:
| Species | Comparison | regions | annual3 O | monthly3 O | phenotype3 O |
|---|---|---:|---:|---:|---:|
| CA | introduced vs native |50|.087186|.233126|.568641|
| CA | native leave-region-out |40|.224426|.398024|.561432|
| CV | introduced vs native |74|.107935|.226995|.522169|
| CV | native leave-region-out |37|.251616|.413552|.530436|

Descriptive native-geographic benchmark: at equal observer depth, introduced regions have substantially less climatic overlap than native leave-out regions, while average phenotype overlap is similar. Reference regions, sampling and environmental support differ; this is not an equivalence or invasion-effect test.

C whole-range record annual raw/matched TV .751983/.751898 (CA) and .619532/.619949 (CV). Given the observed phenotype overlap, the existing mathematical lower bound is .740234/.594214: even the greatest possible reduction compatible with these marginal densities is approximately .011749/.025318 respectively. Thus large remaining TV after common phenotype composition is partly constrained by R3 itself. C adds a direct estimate of the matched joint representation, but cannot be counted as an independent strong ecological discovery or solve the signed redistribution question. D1/D2 remain informative diagnostics with distinct support.

## Scientific decision, not an imposed manuscript revision
R3: retained observed floral repertoire under strong climatic displacement; use directional geometry, identical-record density and native-region benchmarks with the original annual-core/Stability distinctions. R4: ask which signed frequency shifts are repeatable across destinations versus destination-specific; the joint prediction is unsupported, the marginal patterns are exploratory. Keep original PR216 local conditional comparisons as a distinct within-introduced question; do not substitute C or the broad profile contrast for their estimands. The outstanding discriminating comparison is to calibrate whole-destination signed redistribution against **native regional geographic subsampling**, matched on effective observation depth and geographic structure, with leave-region-out references and disjoint observers. This addresses whether repeated marginal directions are exceptional relative to ordinary within-native-range variation. Current aggregate A native controls contain unsigned overlaps, not equivalent signed profiles; they do not supply that test. Source ancestry, actual independent origins, sex/stage, image calibration and causal selection are unavailable. No new raw-data workflow launched and no causal claim. Do not resume manuscript editing before author settles Part II's scientific questions.
