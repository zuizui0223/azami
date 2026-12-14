# Part II climatic correspondence test: completed, 2026-12-14

**Both species have insufficient comparable introduced regions under the frozen specification. The test supports neither a recurrent reduction nor a species-wide opposite direction. This is not rejection of the biological lag hypothesis or evidence of equivalence.**

The [design](PART2_CLIMATIC_MI_TEST_DESIGN_20261214.md) was frozen at b3cd35818c781538d936666b929e0694b49f6f9c. Successful calculation: f5231f83e4692fb55fab07fb21c20c1a899df0cb. The intervening change restored the existing protected-source job permissions after an archive-download 403, before empirical analysis. Statistical code and design were unchanged.

## Data and support

The observer-free joint cohort contained 161,089 records: arvense native 45,875 / introduced 40,577; vulgare native 30,560 / introduced 44,077. No observer identities, observer gates, observer weights or thinning entered the test. All records within each retained climate cell contributed. Introduced components below the existing 100-record gate accounted for 87 and 350 records and remain in the source inventory.

| Species | Candidate pairs | Severity gap <=0.10 | Also shared-cell support | Introduced regions with >=3 native controls | Required regions |
| --- | ---: | ---: | ---: | ---: | ---: |
| C. arvense | 213 | 15 | 3 | 0 | 3 |
| C. vulgare | 342 | 40 | 5 | 1 | 3 |

Of 555 candidates, 500 failed the severity caliper; 47 of the remaining 55 failed >=20 records per I/H/R cell and >=2 common cells. All 128 native TDWG3 regions were considered. All 342 legacy PC3 climate comparisons replayed within the fixed tolerance.

## Observed contrasts

J is weighted MI minus its fixed-margin independence-null mean; delta = J_I - J_H. J is a finite-observation-design null-excess statistic, not an exactly unbiased population-MI estimator. Raw MI, null floors, J, sample sizes and numerical errors are retained.

| Species / component | Geography | Native controls | Median delta, nat |
| --- | --- | ---: | ---: |
| arvense I001 | North America | 2 | -0.013080 |
| arvense I003 | Australia | 1 | +0.032419 |
| vulgare I001 | North America | 4 | +0.001162 |
| vulgare I006 | Uruguay | 1 | -0.004824 |

The other five introduced components had no eligible controls. Arvense I001 had two negative contrasts. Vulgare I001 had two negative and two positive contrasts. Three of the eight individual contrasts changed sign after null centering. Reused controls and observations are not independent sign-test replicates.

The 8 deltas were arvense I001-KAM -0.003719, I001-KRA -0.022441, I003-SPA +0.032419; vulgare I001-ALT +0.023091, I001-NCS +0.007179, I001-SPA -0.024409, I001-WSB -0.004856, I006-POR -0.004824 nat.

## Uncertainty and decision

The 999 synchronized bootstrap draws used 327 physical 5-degree blocks, retaining fixed cells, weights and regional rosters. Seven comparisons had too many undefined replicates for finite adverse rank bounds. The remaining vulgare I001-WSB comparison had lower 5% / upper 95% guarded bounds -0.088433 / +0.042809 nat, spanning zero. No individual comparison established a directional effect.

Vulgare I001, the only region with >=3 native controls, had a defined regional median in 520/999 replicates; 479 were undefined. Every regional median had unbounded spatial limits. Both species decisions are `insufficient_introduced_regions`. Temporal recovery, genetic sorting and plasticity were not identified by this cross-sectional comparison.

## Verified completion

[Successful run 49234923541](https://github.com/zuizui0223/azami/actions/runs/49234923541), job 151467391391; aggregate artifact 16727510715, `part2-climatic-mi-test-aggregate`.

ZIP SHA256: `6fe91d143d40cc1937cd71fe11d77a5c0c236525b0377edb8457f44dbdecd85d`.

GitHub digest, ZIP CRC, 12-file allowlist, all table hashes/rows, provenance and the runner verifier passed. A separate implementation passed 9 audit groups, including all 7,992 triplet bootstrap rows, fixed-roster medians, missingness, adverse ranks 49/949 and final decisions, without importing the runner or core. Aggregate auditing cannot reconstruct individual climate/trait assignments; per-arm bootstrap MCSEs are not exported, so direct guard verification is limited to point estimates, with bootstrap symmetry, ordering and aggregation checked separately.

Geographic labels were verified against authenticated legacy aggregate component counts/cells and the original authority. No raw records, coordinates, identities or source keys are included. The formerly pending empirical test is completed; its inconclusive result is distinct from a manuscript-framing decision or hypothesis rejection.
