# A: bidirectional regional HDR coverage — aggregate checkpoint (2026-12-10 JST)

While B run 48467937775 is computing, reopened the actual completed A ZIP /mnt/data/github-actions-artifact-16363638749.zip, SHA256 ccac0c789d45929a450bc61c9acae19c936fd1442e47b3db16981947a3472e0f (matches API), all 7 CRCs pass. Read comparison.csv and paired_space_contrasts.csv, join on the existing species/comparison/scale/region/continent keys. Restrict to complete_weights=3 and TDWG3, i.e. identical full-record/observer/depth16 roster and all three spaces. Equal region means; no refit, new tests, or new support choice.

For each comparison, S_target = V_intersection / V_target and S_reference = V_intersection / V_reference. The latter measures how much of the reference HDR is represented in the target HDR, not how many native individuals or alleles are retained. Averaging ratios by region is not the ratio of pooled volumes. Both directions are necessary to distinguish high target containment from representation of a broad portion of the reference repertoire. Different axes, density/geometry, numerical smoothing and finite-depth effects remain; neither ratio is a physiological or availability-corrected niche metric.

## Mean target and reference directional HDR volume sharing (annual3 / flowering3 / trait3)

| Species/comparison | Groups | Weight | target share | reference share |
|---|---:|---|---|---|
| CA introduced vs native |50|record|.6091/.6966/.9638|.1354/.3099/.7098|
| CA introduced vs native |50|observer|.6184/.6841/.9564|.1345/.3170/.7103|
| CA introduced vs native |50|depth16|.2910/.4286/.6634|.1117/.3029/.6225|
| CA native leave-region-out |40|record|.7067/.8200/.9296|.2042/.4471/.7746|
| CA native leave-region-out |40|observer|.7021/.8163/.9263|.2001/.4498/.7566|
| CA native leave-region-out |40|depth16|.4922/.5729/.6502|.2196/.4514/.6373|
| CV introduced vs native |74|record|.5872/.6806/.9201|.1231/.3140/.7869|
| CV introduced vs native |74|observer|.5755/.6779/.9204|.1236/.3397/.7722|
| CV introduced vs native |74|depth16|.3338/.4042/.6245|.1209/.3214/.6218|
| CV native leave-region-out |37|record|.7699/.8216/.9369|.2248/.4552/.7970|
| CV native leave-region-out |37|observer|.7526/.8079/.9287|.2281/.4774/.7585|
| CV native leave-region-out |37|depth16|.5541/.5614/.6413|.2577/.4722/.6116|

In introduced groups, reference-side trait share exceeds both environmental shares in CA50/50 and CV74/74 under both full weights; 50/50 and73/74 in fixed depth16 means. Target-side comparisons not universally ordered: CA45/50 and CV50/74 full record; 41/50 and49/74 observer; 46/50 and58/74 depth16. Jaccard trait exceeds both climate Jaccards in all 124 introduced groups under all three weights. This is consistent with broad reference-repertoire representation, rather than high one-sided containment alone. Native calibration shows related patterns; no introduction-specific causal inference. Trait reference-share range under full record CA .3930-.9654 and CV .4833-.9883, so don't imply that every region retains exactly the mean. No independence, sampling CI, p-values or proof of equivalence. Depth16 averages four fixed disjoint observer draws; not interchangeable with full-weight estimates.

B remains active; original source restoration and synthetic gates passed, empirical partition/heldout score step in progress at this check. No B output/artifact yet. Do not rerun, add another model, infer sex/stage, or modify manuscript/main.