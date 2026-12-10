# Regional continuous common-climate means and matched native context — completed (2026-12-11)

## Execution and verification
Original run48649889933 failed at missing CSV suffix in benchmark reader, before empirical output. Fixed ab6dee8a, no change of estimand, source cohort, weighting, climate resolution, support thresholds, or authorization. [Replacement run48658486596](https://github.com/zuizui0223/azami/actions/runs/48658486596), job149552683121 SUCCESS, all signed moment tests, original source restoration, benchmark retrieval, empirical computation and private cleanup passed. Actual ZIP16462600935 independently opened in current runtime, SHA256 cf661efe7f0c92e48e8c90a2e6a3bb2faea70496afbfba5edf8953f0b71bc4b1, all three CRCs pass; COMPLETE161089 records,201 regions,1809/1809 complete region/trait/support rows,72 original summaries. PR234 and PR243 original ZIPs reopened and verified against immutable SHA256 02615e39ee78e2e775d924c4cf0e9a2370cae81139a21614944c73bd2bb866a2 and a1abe903f072fad54748e1b3ff971c64a83d937b6745fbe13f2887b872699ec3. Exact independent replay: 1809 raw mean/count/annual overlap rows against PR234/243,603 native-represented shared mass rows, all original72 summaries, ESS flags and mass/mean/sign decomposition; maximum absolute numeric error 2.48690e-14. A local audit helper initially compared scalar and vector NaN masks without broadcasting; corrected before any matched results and reran successfully. No scientific settings changed. No additional raw-source fit in this audit.

## 1. Regional continuous mean shifts on shared occupied annual PC1–3 climate
Each introduced TDWG3 region uses pooled contemporary native reference; native leave-region-out (LOO) uses remaining native. Record-only, annual climate, original fixed source and region eligibility. Shared climate density m=min(p_native,p_target) normalized within each comparison; these are occupied-climate comparisons, not D1 availability matching. Equal-region summary, native trait SD units. No trait classes.

|Species/scope|Regions|Raw chroma shift|Shared-climate shift|Positive shared shift|ESS20 regions|Average shared climate mass|
|---|---:|---:|---:|---:|---:|---:|
|CA all introduced|50|-.004064|+.032001|23|48|.105778|
|CA North America|46|+.001077|+.040038|22|44|.104180|
|CA other|4|-.063190|-.060427|1|4|.124154|
|CA native LOO|40|-.023289|-.005430|15|35|.256898|
|CV all introduced|74|+.148718|+.169274|59|71|.126930|
|CV North America|57|+.189980|+.207717|48|57|.150145|
|CV other|17|+.010368|+.040377|11|14|.049090|
|CV native LOO|37|-.007392|+.031314|24|35|.285551|

All three fixed support floors preserve the same positive counts for CV chroma; North America mean shift +.207475 to+.207717. All57 North American CV regions pass shared-climate reweighted record ESS20 in both arms, for every support floor. Non-North-America 14/17. Mean fraction of each region's common climate density with positive conditional mean shift: CV North America .821252, other .545494, native LOO .556859. This is equal-region mean of probability fractions, not significance or fraction of individuals increasing. All74 individual target-region omissions (fixed native reference, fixed regional estimates) preserve CV mean shared-climate shift +.164092 to+.176546, contrast with native LOO mean +.132778 to+.145232. Removing North America gives +.040377, excess over native LOO +.009063. Not a recalculated pooled common climate after deleting a region. Geographic overlap differs substantially across scopes.

## 2. Outcome-blind matching to ordinary native-region context
Fixed retrospective design618d3e66 before matched outcomes. Reuse exactly PR236 previous descriptive calipers (absolute annual climate TV difference <=.05; count sensitivity also absolute log2 target record ratio <=1), max-cardinality minimum-cost assignment without reuse within a scope. Same pair assignment across traits/floors. Match scalar climate-overlap degree, not climate coordinates, climate histories, sources or independent locations. 1827 matched trait/floor rows (203 pair assignments counted across 12 separate species/scope/rules),108 summaries,552 unmatched roster rows,1179 omission rows. No p-values. Different scopes reuse controls. Two input audits and all summary identities passed as above.

|Species/scope|Fixed matching|Pairs|Mean intro-minus-native LOO common chroma contrast|Positive pairs|Leave-one-pair-out range|
|---|---|---:|---:|---:|---:|
|CA all introduced|climate only|23|+.046579|16|+.031288 to+.070863|
|CA all introduced|climate+count|20|+.008318|13|-.007899 to+.033649|
|CA North America|climate only|23|+.054509|15|+.039578 to+.079153|
|CA North America|climate+count|19|+.008504|12|-.008604 to+.035252|
|CA other|climate only|4|-.091426|2|-.159808 to+.001770|
|CA other|climate+count|4|-.018751|2|-.062909 to+.020646|
|CV all introduced|climate only|28|+.184088|23|+.156208 to+.208272|
|CV all introduced|climate+count|22|+.161970|15|+.125070 to+.190316|
|CV North America|climate only|28|+.225075|23|+.206227 to+.250777|
|CV North America|climate+count|22|+.186765|16|+.151046 to+.216292|
|CV other|climate only|6|-.128909|1|-.172923 to-.094373|
|CV other|climate+count|4|-.030286|2|-.107868 to+.056989|

CV North America climate+count: mean absolute alpha difference .024530; mean absolute log2 count ratio .303024; matched introduced mean+.165712, matched native LOO -.021053. All three floor estimates+.186651 to+.186765, 16/22 positive, 20/22 pairs both regional comparisons ESS20, that subset mean+.245616 (16/20 positive). The matched roster is a subset of57 North American regions, not all57. Other region subset only4/17, unresolved general direction. CA chroma matched count contrast small and one-pair omission crosses zero, retain. North America climate+count all_common shape/angle results: CA angle+.036812 (12/19), outline-.078435 (4/19 positive); CV angle+.072173 (13/22), outline+.025316 (12/22). Other traits not identical to chroma; CV angle and outline absolute observed means are not necessarily positive (these are excess over matched native LOO). Do not promote post-hoc trait-specific tests or general adaptation law.

## Interpretation
The regional continuous chroma result strengthens the descriptive claim of geographically concentrated repeated phenotype-frequency redistribution in CV, particularly North America. Shared annual PC3 occupancy adjustment and matching on overlap degree and record count do not remove the North American contrast. It is not proof of within-population longitudinal increase, exact five-axis climate equality, independent introductions, heritable change, adaptive selection, or climate-independent mechanism. Non-North-American comparison support is much weaker and negative/null matched contrast retained. Existing PR249 arbitrary source-mixture nonidentification, PR259 five-variable support limitations and photographic/phenological/sex/stage alternatives remain. Stop additional climate tuning; distinguish source-history and measurement alternatives from descriptive geographic recurrence. No manuscript, main, Part I or original estimator changes. Reproducible local script audit_match.py and CSVs (matched_pairs, matched_summary, unmatched, omissions) provided with this analysis; no new claim of independent biological replication.