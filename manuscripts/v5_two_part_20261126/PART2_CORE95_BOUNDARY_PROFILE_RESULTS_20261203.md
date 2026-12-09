# Original Figure 4 novel-only cell profile — verified 2026-12-03

Run [47011524450](https://github.com/zuizui0223/azami/actions/runs/47011524450) succeeded (job 143930329226, source e53f8e2e20df49a8ba6e7aef9dcce890dbe7f7a6). Artifact 15675747453, 4977 bytes, SHA-256 5e75b1487e89cc94a04aad448a89ccda12adc948f121d4206306cb317d2dd308. Downloaded ZIP SHA and CRC passed. Receipt CORE95_BOUNDARY_PROFILE_COMPLETE. Counts 16 rows, agreement 2, profiles 64, matched 16, native scale 16. Exact classifications of all 220 original PCA-core95 novel-climate cells agree between both reconstructed R and independent Gaussian density cutoffs. CA 30/30 shared (9 blocks), no novel-only observations; CV 177/190 shared (21 blocks), 13 novel-only (8 blocks). The 13 are identical cells under both methods, not merely the same total. Estimated shared volume remains 98.3/81.5%. All cells lie in the novel-climate trait HDR; no observations outside both HDRs. The independently integrated boundary is not an exact numerical reproduction of the R random point set.

## C. vulgare: actual original cell-median observations

| Axis | Shared, mean (177 cells) | Novel-only, mean (13 cells) | Geographically matched difference in native SD |
|---|---:|---:|---:|
| Annual mean temperature | 9.434 | 11.765 | +.296 |
| Temperature seasonality | 682.719 | 661.865 | −.056 |
| Annual precipitation | 926.167 | 1171.923 | −.251 |
| Precipitation seasonality | 58.660 | 58.662 | +.400 |
| Mean shortwave radiation | 17.142 | 16.584 | −.063 |
| Angle (degrees, image-referenced) | 62.581 | 100.958 | +.930 |
| Chroma C* | 31.633 | 50.900 | +1.819 |
| Projected outline ratio | 1.007827 | 1.032064 | +.206 |

Climate figures are the extracted original CHELSA numerical fields; BIO04/BIO15 are seasonal indices. All 13 novel-only cells have a geographically matched shared cell from the same 20-degree block (13 pairs, 8 blocks), location-only matching, no new significance tests. Region-equal matched standardized differences: annual temperature +.373, temperature seasonality −.151, annual rain −.082, rain seasonality +.677, radiation −.045, angle +1.275, chroma +.994, outline +.295. The direction of the raw precipitation mean contrast reverses after geography matching; the raw BIO15 mean contrast is essentially zero. The matched BIO15 difference is a descriptive candidate, not a demonstrated effect. Novel-only angle/chroma means are higher, but their SDs are also high (1.861/1.811 native SD units). 9/13 and 10/13 lie above the respective native cell-median q80; 2/13 and 1/13 below q20. Conditional group profiles identify what lies outside the original density boundary; because trait values define the groups, comparing these traits is circular as an independent significance test. They do not establish that the two upper-tail traits occur together in each cell or that outline is irrelevant to the joint boundary. No CA contrast when no novel-only cells exist.

The most direct next check of the existing-variation hypothesis is whether the previously observed shifts in tail frequency remain when both endpoints of the original geographic pairs lie within the native joint-trait HDR. Keep the original matches (no rematching), exact frozen native cutpoints/observation eligibility, equal cell weights, and the original pair-region structure. Classify using the fixed native boundary; retain the full matched comparison and report its decomposition into inside/inside and any-outside pairs, subject to small-group aggregate disclosure limits. An outcome-conditioned subset cannot supply an independent confirmation or a causal test of selection. No new significance search; compare effect sizes and block uncertainty as a conditional sensitivity. If the low-chroma decrease persists within native-supported cells, it is consistent with redistribution among familiar phenotypes rather than being driven entirely by the rare novel-only cells.

No main manuscript, figure binary, restricted input, or original result lock changed.

## Fixed shared-support sensitivity launched

[Run 47012523787](https://github.com/zuizui0223/azami/actions/runs/47012523787), source `ff6cb2d7034529308eb89d4388e42166dd067243`. Code: [v143_shared_support_redistribution.py](../../analysis/v5/v143_shared_support_redistribution.py). The original 30/146 paired-cell matches and original observation-level native joint support and quintile cutpoints are fixed. Independently recover both previously verified native Gaussian boundaries. Reproduce all six focused tail contrasts per species before evaluating a subset. Report the distribution of both endpoints' HDR membership, all-pair versus both-inside conditional tail effects and paired geographical-block percentile intervals, and their exact additive decomposition (inside plus outside contributions to the original all-pair mean). No rematching or new p-value family. Small groups remain suppressed. This is a sensitivity conditioned on an outcome-defined subset, not independent confirmation or a causal test. Results pending at launch.
