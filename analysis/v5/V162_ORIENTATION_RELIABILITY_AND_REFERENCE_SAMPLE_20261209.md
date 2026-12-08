# V16.2 — orientation measurement reliability and fixed reference-audit roster (2026-12-09 JST)

## Scope and actual execution

Follow V16.1 measurement validation, not another search for significant rainfall coefficients. All environmental models, five climatic variables, 80-taxon cohort, regional support, bandwidth, and historical/sensitivity results remain untouched. Reuse the authenticated V16.1 orientation-usable head rows (436645 total, 395257 joint complete) and common80 sample (153496 observations, 428049 angle-usable heads, 390630 joint complete). No new R1/R2 fit.

## Measurement implementation audit

The source declares continuous_trait_version=v2 and orientation_reference=exif_oriented_image_vertical. The exhaustive shard script legacy/ch1_global/v2/72_run_exhaustive_continuous_trait_shard.sh invokes 56_run_primary_traits_continuous_v2.py, which explicitly substitutes orientation_measurement_v2 for the older stem-relative method in 52_measure_primary_traits_continuous.py. Audited at 80f1f915b49f18a87f0b39cd53f3e02bc12a4cb2. The v2 function estimates the first PCA axis of central foreground pixels, chooses its sign using median projection of visible floral pixels, and calculates arccos of its dot product with image up (0,-1). Confidence includes template matching, mask quality, anisotropy, sign evidence, floral coverage. Original usable rule includes confidence >=.65 and horizontal-flip delta <=20 degrees. Hence colour/outline and orientation quality are not fully independent; the legacy stem_line_score output in v2 is sign evidence, not a measured stem line. An EXIF-oriented image does not identify real-world gravity or 3D orientation. The older stem-relative function is NOT the function used by the v2 wrapper.

## Matched repeat-photo consistency

Use exactly the same photos containing at least one joint-complete head in each of the two measurement representations. For each photo, compute median angle using all orientation-usable heads vs joint-complete heads. All unordered photo pairs within each observation; one mean per observation, equal observation mass within accepted taxon, equal taxon mass. 499 paired multinomial taxon-bootstrap draws, seed 20261112. 220961 shared photos in common80; 45164 observations with >=2 shared photos, 112629 repeat photos, 103431 pairs, all 80 taxa. Photo pairs are NOT independent; different photos may show different heads, different viewing angles or times.

| Quantity | Orientation only | Joint complete | Paired joint minus orientation |
|---|---:|---:|---:|
| Mean absolute inter-photo angle difference (degrees) | 44.003997 [42.934992,45.064714] | 44.704318 [43.603251,45.745579] | +.700320 [.476905,.881388] |
| Fraction of absolute differences >30 degrees | .548168 [.535027,.560661] | .549333 [.536459,.560536] | +.001165 [-.002517,.004830] |
| Exactly two shared photos: absolute difference (30289 observations) | 43.416962 | 44.181701 | +.764739 [.471812,1.032514] |

No improvement in this repeat-photo agreement measure from the complete-head restriction. Difference is small relative to the 44-degree overall disagreement. Cannot interpret all discrepancy as detector measurement error, because the same physical head was not tracked. The conditional pointwise intervals do not correct spatial/observer dependence. Horizontal mirror differences by QC class are approximately .9-1.1 degrees; because mirror consistency was already an orientation eligibility criterion, this is not independent validation. A horizontal reflection preserving image vertical cannot validate camera orientation or physical gravity.

## Archived independent botanical descriptions

Reuse the strict 11 species names/states from legacy/ch1_global/v2/validation/literature_orientation_external_evidence.csv at the pinned commit above. All 11 names map uniquely to accepted concepts in the authenticated historical source; ten fall within the 80-taxon common sample, six erect and four nodding. Ambiguous/developmental-stage descriptions remain excluded as in the original contract. Compare taxon medians on identical common80 observations; 210 exact assignments, one-sided direction as pre-existing literature contract, not new independent species or individual measurements.

| Representation | Erect group median | Nodding group median | Difference | Exact one-sided P |
|---|---:|---:|---:|---:|
| Orientation only | 72.383192 | 87.054850 | +14.671657 | .076190 |
| Joint complete | 72.573973 | 88.109935 | +15.535962 | .066667 |

Both directionally concordant, neither conventionally significant. This supports neither an individual-level error estimate nor selection of one measurement representation. It is reuse of the existing small literature pilot on the current sample. Do not equate species-level descriptions with 2D image-axis or gravity reference.

## Reference measurement audit preparation

Freeze 240 unique heads from 240 distinct observations/photos, 75 accepted taxa, before inspecting new reference labels. 4 QC classes x 2 within-taxon rainfall strata (above median vs at/below median) x 3 measured-angle bands (0-<60,60-<120,120-180), 10 heads per stratum. Randomized taxon-balanced selection, rarest strata first, seed 20261209; not a population-representative sample. Private stable head-order lookup retained locally, never included in public result. This is the selected audit roster only. The original archived central directory lists CSV/JSON/text, zero image files; none found in current workspace. Independent reference angles obtained=0. Do not label this completed accuracy validation. Next step requires obtaining original photo/crop images with head identities and appropriate access; use two blinded reviewers identifying a directed floral axis in image coordinates, record unscorable heads and disagreement, and assess physical vertical only where independent gravity information exists. Do not choose eligibility thresholds or spatial estimator from rainfall P values.

## Decision and reproducibility

V16.1 showed QC selection/boundary mixing; V16.2 establishes poor repeat-photo agreement but not its source (true differences among heads, camera perspective, or image-axis errors). Classical independent response noise alone need not attenuate a regression slope; no causal attribution of the rainfall coefficient change from these diagnostics. The original positive result is archived, but current unified80 support remains uncertain. No new environmental association or claim of accuracy, and Part II/manuscript unchanged.

Executed aggregate-only package azami_v162_orientation_validation_audit.zip, 8458 bytes, SHA256 6febfc40245d679bce4a4babe72694692389cbae7ac6b81076a6830ffeb9b00f, nine members, ZIP CRC passed. Includes both executed scripts, 18 repeat-photo rows, 4 QC mirror rows, 2 literature rows, 24 sampling-support rows, two receipts, README. Script hashes: repeatability 92df182c8f9df13bbdbee10f9e7c47e1562e1df9eaaada39db62694a1e363687; blind sample ae5822f6179f4f6d363350ca0aeed882996f7b5513c601839f9a737cfc283df3. No private identifiers, photo URLs, coordinates, images, source arrays, keys or audit lookup exported. Requires prior authenticated private V16.1 inputs.
