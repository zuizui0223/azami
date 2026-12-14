# Part II: fixed climatic organization hypothesis test

**Frozen analysis specification, 2026-12-14 Japan time.**

## Question and analysis boundary

Test the directional prediction that jointly measured floral phenotypes are
less organized by climate in introduced geographic regions than in comparable
native regions: the observed trait repertoire may have crossed ranges before
the native phenotype-climate association was re-established.

This specification fixes the next empirical test before calculating its new
trait effects. Earlier exploratory analyses informed the question; this is
not a claim that the whole research program was prospectively preregistered.
There is one primary climate representation, one information endpoint, and
one regional decision rule. Unsupported comparisons remain unsupported.
A result cannot trigger a different climate partition, observer rule,
support threshold, bandwidth, or additional significance search.

The target is the distribution of eligible photographed observations. Use
all eligible records. Do not load observer identities, select one record per
observer, require an observer count, or apply observer weights.

## Frozen sources and restored cohort

Base commit: `f688cd9c6947be16f039c813088f59876fb39712`, from
`analysis/part2-coordinate-trait-distance-20261214`.
New branch: `analysis/part2-climatic-mi-test-20261214`.

Reuse `part2_coordinate_trait_distance.restored_joint` and the column-limited
`part2_coordinate_trait_inventory` readers. Keep the original WCVP native
and explicitly introduced status, wild-observation eligibility, coordinate
validity, and joint validity of the three existing image-derived traits.
There are 161,089 eligible joint records:

| Species | Native | Introduced |
| --- | ---: | ---: |
| Cirsium arvense | 45,875 | 40,577 |
| Cirsium vulgare | 30,560 | 44,077 |

The runner authenticates the encrypted original metadata and measurements,
their decrypted content through the inherited loader, the 350-name authority
archive, and the PR329 aggregate reference. Workflow archive SHA256 pins are:

| Input | GitHub source | SHA256 |
| --- | --- | --- |
| Original metadata | Release asset 658986481 | dfa98fa162a8029cb6477adf4c26ffc5819cc916a0513d32da14d78d845ab4b0 |
| Original measurements | Release asset 659010325 | 111c8fb668265a623c948b635dea68b5182f0a2be04d91ec03bda056b608eb60 |
| WCVP authority | Actions artifact 12244160272 | ec0e3b67c2fb81d4d1dd8a9215585e4523abcbf8085959854ec80dc826a56ca1 |
| PR329 regional reference | Actions artifact 16703289736 | a30f12a6e78fc4ae59c97775c45007188b66e7944292370ce9108ffac3c09b1f |

The reference is for source and geographic provenance, not to preserve its
old observer-selected eligibility. No previous ecological effect estimate
is an input to this test.

Extract the five original annual CHELSA variables at exact original pixels
using the inherited full-coverage extraction. Verify each complete source
TIFF against its registered SHA, grid, nodata, scale and offset; remove it
after extraction. The authority-based land mesh is retained for the existing
source-completeness checks only. It does not enter the information endpoint.
Do not replace the full sources with the historical native-only tile cache.
A cohort, source, climate, or provenance mismatch is an execution error, not
a reason to silently alter eligibility.

## Coordinates, regions and climate-only support

For each species, retain the existing native mean and population-standard-
deviation scaling of the five annual variables. Reuse native SVD PCA, its
first three scores divided by their native standard deviations, and native
0.2/0.8 boundaries. This defines at most 27 coarse climate cells. There is no
original-five-axis sensitivity analysis in this test.

The three joint trait axes retain their established order: corolla chroma,
image-referenced orientation angle, and projected outline aspect ratio.
Global-native 0.2/0.8 boundaries define low, middle and high categories,
giving 27 joint phenotype states. Trait values equal to either boundary
remain in the middle category. Climate binning retains the inherited
right-side insertion convention at its boundaries. Native transformations
and cutpoints include the held-out native region; these are common
descriptive coordinates, not an out-of-sample predictive validation.

An introduced region I is an existing 500 km connected component of occupied
0.5 degree geographic cells, retaining the original spherical-distance
algorithm and component labels. Keep introduced components with at least
100 joint records. Remove the old component observer gate.

Enumerate every native TDWG3 region H: 71 for C. arvense and 57 for
C. vulgare. Define R as all remaining native joint records. Do not inherit
the smaller PR329 native roster, and do not impose a new 100-record threshold
on H. Tiny native regions remain accounted for, including in R.

For each I/H/R candidate, establish support using coordinates and climate
alone, before calculating its phenotype information:

1. Calculate both I and H exterior climate mass against the same R-based
   95% climate HDR. Retain the existing bandwidth 0.5, grid step 0.25,
   Gaussian truncation and exact membership adjoint. Require an absolute
   severity difference no larger than 0.10.
2. A retained climate cell must contain at least 20 records in each of I, H
   and R. Require at least two retained cells.
3. Let p_ac be the fraction of all records in arm a occupying cell c.
   Set m_c = min(p_Ic, p_Hc, p_Rc), and normalize these masses over the
   retained cells to obtain common positive weights w_c.
4. Retain all supported H controls for I. A regional summary is qualified
   only with at least three supported H controls. A species-level recurrence
   decision requires at least three qualified introduced regions.

Export the complete geographic and candidate-support inventory, including
failed gates and their reasons. Do not select controls by trait outcomes.
Fix all region rosters, qualification, climate cells, weights, cutpoints
and control lists before effect estimation and bootstrap.

## Weighted information and the null-centered contrast

For each retained arm, let q_acs = n_acs / n_ac be its 27-state phenotype
distribution in climate cell c. On the identical common support and weights,

```text
MI_a = H(sum_c w_c q_ac) - sum_c w_c H(q_ac)
J_a  = MI_a - E_0[MI_a]
delta_IH = (J_I - J_R) - (J_H - J_R) = J_I - J_H
```

Use natural logarithms; information is in nats. Keep negative J values.
Do not rarefy to 20 records: 20 is the support threshold, and all retained
records contribute to each cell distribution.

The null expectation preserves the integer climate-cell totals and the
27 phenotype-state totals within that arm's retained support. Generate
fixed-margin random contingency tables with SciPy's Patefield sampler,
which implements the corresponding uniform labelled-record assignment
under independence. Apply the same fixed w_c to every null table.
Do not replace w_c with the arm's empirical climate frequencies.

A table with one occupied phenotype state has exactly zero observed and
null information. Handle this deterministic case analytically rather than
calling a random-table sampler on a degenerate margin. The same exact-zero
rule applies to a one-row table in source-free tests; empirical comparisons
still require at least two retained climate cells.

Use 8,192 null draws for each point estimate. Report observed MI, null mean,
null standard deviation, its Monte Carlo standard error, and J. This is a
finite-observation-design **null-excess information statistic**. Null
centering does not make it a universally unbiased population-MI estimator,
does not exactly remove every sample-size effect under an alternative,
and is not itself a spatial significance test.

Calculate J_R for point diagnostics only. R cancels algebraically in the
primary contrast and is not an independent difference-in-differences
replicate. There is no R bootstrap or extra numerical R term.

For each triplet, let e = 6 * (MCSE_I + MCSE_H). Retain delta, delta-e and
delta+e. This is a conservative numerical-integration guard, distinct from
ecological sampling uncertainty. An identical-margin null uses a
deterministic seed based on margins, weights and the fixed analysis seed;
do not search seeds or add draws in response to a promising result.

## Fixed spatial uncertainty calculation

Use 999 spatial bootstrap replicates. Partition the physical world into the
existing 5 degree latitude-longitude blocks. Form one union of occupied
blocks from all 161,089 source joint records, across both species and both
ranges. In each replicate, draw a multinomial sample of this union with its
original number of blocks and equal block selection probabilities.

Apply the same selected block multiplicity to every record in that physical
block, synchronously across species, I/H/R memberships and all comparisons.
Do not resample overlapping controls or regions independently, create
species-specific block labels, or draw individual records independently.

The original candidate rosters, supported controls, region qualification,
cuts, supported cells and w_c stay fixed. Do not recompute support, severity
or weights in a replicate. The bootstrap changes only record multiplicity
within the original support. Use 512 null draws for each bootstrap I/H
information value and apply the same six-MCSE sum guard.

If any originally retained I or H climate cell is empty in a replicate,
that triplet is undefined. A region replicate is undefined if any member
of its fixed eligible-H list is undefined. A species replicate is undefined
if any member of its fixed qualified-I list is undefined. No substitute
cell, control, region or valid-only denominator is allowed.

For each point estimate and replicate, first take the median across the
fixed H controls for each I, then the median across qualified I regions for
each species. Carry delta-e and delta+e through these two medians separately,
in addition to the central delta. Thus the numerical guard is propagated
before the final species uncertainty decision.

Use the core's empirical rank quantile without interpolation:

```text
upper_zero_based_rank = ceil((B - 1) * q)
lower_zero_based_rank = floor((B - 1) * q)
```

For B=999, the upper 95% bound is the 950th smallest value (rank 949);
the lower 5% bound is the 50th smallest value (rank 49). These use the
conservative outward rank on each side rather than a shared higher rank.
Before selecting an upper bound, replace every undefined or nonfinite
replicate with positive infinity. Before selecting a lower bound, replace
it with negative infinity. Retain all 999 replicates in the denominator.
An infinite bound is explicitly unavailable for directional support; do
not export a nonstandard JSON infinity or remove failed replicates.

Use the upper 95% rank of the guarded species upper medians to test the
negative prediction; use the lower 5% rank of the guarded species lower
medians for a clear opposite-direction result. These are one-sided
bootstrap percentile bounds, not a label-permutation p-value.

## Precommitted decisions and interpretation

Decide separately for each species.

- **Insufficient support:** fewer than three qualified I regions, or the
  required directional uncertainty bound is unavailable. Report the support
  failure and any descriptive estimates; do not relax gates.
- **Supports the lower introduced-organization prediction:** a strict
  majority of qualified I regions have point guarded upper medians below
  zero, and the guarded species upper 95% bootstrap bound is below zero.
- **Clear opposite direction:** a strict majority of qualified I regions
  have point guarded lower medians above zero, and the guarded species lower
  5% bootstrap bound is above zero.
- **Unresolved:** the supported design meets neither directional rule.
  A zero-crossing interval, positive central estimate alone or lack of
  significance does not establish equality.

Only support in both species justifies the shared two-species statement.
Support in one species with the other unresolved is species-limited.
Support in one species and a clear opposite result in the other is mixed
and species-dependent. Do not pool the nine historically large introduced
components into independent observations to override a species result.

A supported negative result is consistent with weaker climate organization
of the observed introduced phenotype distributions under this fixed design.
It does not by itself identify delayed genetic sorting, establish a time
trajectory, reject all phenotypic-plasticity mechanisms, or demonstrate an
evolutionary cause. Spatial bootstrap uncertainty is conditional on the fixed
coarse climate representation and geographic block design. Historical
introduction age is not tested in this primary analysis.

## Execution, privacy and completion

The workflow runs source-free mathematical and support/bootstrap contract
tests before retrieving the four input archives. Only the empirical runner
step receives the two decryption-key environment variables. It uses the
existing protected restore and full-climate infrastructure; no new data
source or observer input is introduced.

Keep source identifiers, raw coordinates, decrypted tables, individual
records, geographic block assignments and cell-by-state tables private.
Delete private inputs and temporary rasters even if a step fails.
The public artifact is an allowlisted set of aggregate inventory, support,
contrasts, summaries and provenance only. Run the aggregate verifier after
cleanup and before upload. The receipt records source and code digests,
fixed constants, support counts, all statuses and bootstrap undefined counts.

A source or invariant failure is an execution error. Insufficient scientific
support is a completed test with an explicit inability to decide. Success
requires a downloaded, checksum-verified completed aggregate artifact whose
schemas and receipt pass independent verification. Neither submitting a
workflow nor passing source-free tests is the empirical result.

