# Part II: regional comparison of equal-depth within-climate floral diversity

Frozen before the regional results; 2026-12-14 Japan time.

## Current evidence and target

The completed PR328 run 49105226843 (artifact 16672598917, SHA256
9cf1a386bd06f389875b48b8c3dfb356cef8c6672c5f26c6871bdc8c69f53fcf)
retained positive pooled Cirsium vulgare within-climate alpha and common-climate
overall gamma contrasts at record depths 20, 50 and 100 in all 48 existing
specifications. Median D1 alpha increases were 5.006%, 6.684% and 6.415%;
corresponding gamma increases were 6.718%, 7.608% and 7.403%. C. arvense had
mixed directions. The former beta-decrease interpretation did not survive
finite-depth standardization and is no longer a robust conclusion.

The next question is whether greater within-climate diversity recurs in
individual introduced regions when compared with the observed variation
among native regions. This analysis has one primary endpoint: expected
Shannon alpha at 20 distinct records per shared climate cell. It does not
add beta/gamma simulations, observer mechanisms or new environmental drivers.

## Fixed comparison

For each introduced geographic component I and frozen native TDWG3 region H,
define R as all remaining native observations. Retain the same original
500 km occupied-cell geography and the original PR282 native region roster.
Require exact reproduction of component names, counts, observer counts,
occupied-cell counts, component coverage, and native H/R counts against the
pinned PR282 artifact 16602309704 (SHA256
3a4e3fb10a423b989f832b78c3cc6f2557a3b0c426e3e2d0260c95aa42872250).
The expected inventory is 3 introduced components and 40 native regions for
CA, and 6 introduced components and 37 native regions for CV. The runner
derives its candidate count from the authenticated source roster and exports
the complete inventory, including all unsupported candidates.

Use global-native frozen trait .2/.8 boundaries in the established order
chroma, image-referenced angle, projected outline. PC3/coarse is primary;
original5/coarse is the one predefined resolution sensitivity. Global-native
PC coordinates and boundaries include H: these are common descriptive
coordinates, not an out-of-sample predictive validation. Continuous climate
values are not exactly matched within the coarse cells.

Within each triplet, require I, H and R to have at least 20 records and 10
observers in a climate cell. Use the shared weights
m_c=min(p_Ic,p_Hc,p_Rc), normalized over retained cells. Compute exact expected
plug-in Shannon alpha for 20 distinct records drawn without replacement from
each finite observed cell roster. Report exp(E H), not E exp(H).

Compute both I and H climate-exterior masses against the same R-based
95% climate HDR, retaining the original smoothing and membership algorithms.
The pre-existing severity caliper is 0.10. Test the caliper using climate
alone before estimating the trait contrast. Do not reuse the old, differently
referenced severity classifications as the new eligibility result.

## Endpoint and support

The primary contrast is
(H_alpha_I-H_alpha_R)-(H_alpha_H-H_alpha_R)=H_alpha_I-H_alpha_H.
The reference cancels algebraically after fixing a common support and
weight. It is not an independent difference-in-differences causal estimate.
Report 100*(exp(H_alpha_I-H_alpha_H)-1) for each supported triplet.

The support table includes every I/H/representation candidate, climate-only
severity and caliper outcome, all arm sample sizes, eligible and shared cell
counts, common mass, arm retained mass, and diagnostic cell support at
20/50/100 records. Only the 20-record alpha contrast is estimated here.
Failure of a scientific support gate is an explicit status. Invalid input,
schema, cohort or replay raises an error and prevents the result export.

Retain one- or two-control contrasts individually but require at least three
eligible native controls before a regional calibration summary. Do not change
the caliper or minimum control number after seeing the results. Reference
regions overlap and use different triplet supports; control count is not an
independent replicate sample size. No new p-values or regional causal ranking
are produced.

## Source and execution

Use the unchanged protected restoration of the original 161,089-record S2
cohort, the pinned original climate sources and the existing WCVP authority.
The code reuses the original current-branch cohort and reproduces PR282
geography and climate HDR aggregates before using new trait contrasts.
No new source acquisition or model fitting is introduced.

Source-free tests run before restoration. They cover exact enumeration,
reference cancellation, missing shared support, observer eligibility,
caliper failure, geographic wraparound, and the HDR adjoint identity. The
public export contains aggregate tables and a provenance receipt only.
Private data and temporary rasters are removed even when a step fails;
an aggregate inventory verifier runs before artifact upload.

## Completion criteria

All source and roster replays must pass; all expected candidates must appear
in support.csv; supported alpha rows must exactly match the support status;
all contrasts and exponentiated ratios must agree. Report the actual support
and outcomes from the downloaded, checksum-verified successful artifact.
An executed workflow or mathematical self-test alone is not an empirical
regional result.
