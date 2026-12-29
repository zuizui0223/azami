# Reviewer-access and temporary source retention

Checked 29 December 2026 against the GitHub Actions artifact listing and locked workflow paths. This is an author-side inventory, not a public access link.

| Asset | Purpose | Availability |
|---|---|---|
| Artifact 12257794094, run 39408603488 | authenticated encrypted native S1 source | listed, not expired; expires 18 Jan 2027 10:32 UTC |
| Artifact 17863470412, run 51772169116 | encrypted corrected outline-by-observation source | listed, not expired; expires 25 Mar 2027 10:41 UTC |
| Artifacts 18109582980 / 18109657804 / 18110156726 | v42 locked ecological aggregate replays | listed, not expired; 29 Mar 2027 |
| Artifact 18110905722 | v42 assembled package | listed, not expired; 29 Mar 2027 |
| Release assets 658986481 / 659010325 and artifact 12244160272 | historical S2 metadata, measurement and native-range authority | referenced in successful locked workflow; current availability still to verify separately |

Actions artifacts are temporary. Prioritize author-controlled long-term preservation of the **encrypted original S1 source** before 18 Jan 2027. Preserve source hashes and custody receipts; keys must remain separate and must never be placed in a repository or archive submission. An artifact listing does not establish third-party rights, a working anonymous reviewer link, or permanent backup. The prior owner-side archive needs a separate digest/recovery check.

## Proposed review-input contract (not released)
- Native S1: stable randomized observation/taxon keys, three adopted traits, five climate predictors, spatial/cell and section relationships sufficient to reproduce covariance, matching and counts; licensing and resolution must be audited. For R1 dyadic fits and R2 spatial covariance, generic aggregates are insufficient.
- S2: two species, range labels, three traits and exact five climate predictors plus approved geographic-block inputs for native holdout analyses. No requirement to expose observer account identifiers; preserve equivalent analytical grouping using random pseudonyms where necessary and confirmed feasible.
- Figures: aggregate plot data, exact scripts, example source attribution and permission receipts; avoid redistributing images without permission.
- Release only permitted inputs with an explicit license. If exact locations or other fields cannot be shared, seek editorial agreement on controlled reviewer access and document what is reproducible through that route. Test anonymous access independently; do not expose author identity via repository URLs, credentials, or unredacted metadata.

The custody workflow `geb-v51-encrypted-custody.yml` preserves the two existing exact encrypted ZIP artifacts in a **draft release only**, authenticating ZIP digests, restricting member types, verifying each uploaded asset by redownload and checking draft status before every upload. It never decrypts, publishes a release, or creates reviewer/public access. Verification of remote release assets is required before considering this backup complete.
