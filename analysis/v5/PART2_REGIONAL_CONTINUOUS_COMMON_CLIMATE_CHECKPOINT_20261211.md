# Regional continuous common-climate analysis: benchmark repair and overlap audit (2026-12-11 JST)

The frozen regional continuous design 9b1fd0d6 and original code 47bb4358, workflow 38079810, run48649889933/job149522113669: synthetic signed moment tests, authenticated original source restoration and benchmark retrieval passed. The empirical entrypoint failed before calculating new regional conditional means: load() requested archive member "regional" rather than "regional.csv", KeyError. Private cleanup completed; no new empirical output artifact was created. This is a programming error, not failed ecological support or a negative result. No source access refusal.

Reopened actual previously authorized PR234/PR243 aggregate ZIPs in local runtime. SHA256 02615e39ee78e2e775d924c4cf0e9a2370cae81139a21614944c73bd2bb866a2 and a1abe903f072fad54748e1b3ff971c64a83d937b6745fbe13f2887b872699ec3; all12 CRCs pass. Actual members regional.csv and effects.csv, COMPLETE receipts with original161089 source records, 7839/61920 rows. Patched only CSV suffix and separated benchmark loader for preflight (ab6dee8acb842a9ba4fed69b043c58605d0800b7). Reproduced benchmark selection locally:603 continuous mean rows,201 overlap rows, same201 keys, all603 annual_TV+alpha=1 identity max4.440892098500626e-16. No change to climate scale, cohort, weights, support floors, scientific estimand, source authorization or cleanup. Replacement run [48658486596](https://github.com/zuizui0223/azami/actions/runs/48658486596), job149552683121, synthetic checks passed; source restoration in progress at last check. Empirical continuous region common-climate effects not yet verified. No duplicate run or access workaround.

## Observed support limitation before interpreting regional common-climate means

From the exact existing record-weight annual3 group comparison, alpha = sum min(p_N(e),p_I(e)) (identical to 1-annual_TV). For introduced, pooled contemporary native vs target region; for native LOO, remainder of native vs held-out region. Equal-region averages, count-weighted sensitivity, all fixed regions retained. No new fit. Reproduction code annual_regional_climate_overlap_support_audit.py b10a6c2d.

|Species/scope|Regions|Target records|Equal-region mean alpha|Median|Min|Max|Target-record-count weighted alpha|Mean native represented fraction of shared mass|
|---|---:|---:|---:|---:|---:|---:|---:|---:|
|CA all introduced|50|40471|.105778|.092899|.013334|.287666|.131271|.998780|
|CA North America|46|39532|.104180|.092899|.013334|.287666|.130545|.998759|
|CA other|4|939|.124154|.123120|.050304|.200070|.161854|.999024|
|CA native LOO|40|45573|.256898|.257946|.002999|.517171|.327224|.997680|
|CV all introduced|74|43899|.126930|.106198|.003034|.418122|.169962|.997490|
|CV North America|57|35950|.150145|.140842|.004185|.418122|.192634|.998752|
|CV other|17|7949|.049090|.036189|.003034|.218788|.067426|.993260|
|CV native LOO|37|30392|.285551|.285730|.034376|.523161|.327604|.999578|

Thus CV non-North-America regional common occupied climate mass is particularly small; even North American mean overlap is only .15. Native density floor (>=1e-4 peak) retains most numerical shared mass but does not imply adequate effective record count or reliable conditional means. New direct calculation has both-arm represented and ESS20 diagnostics; report all regions and distinguish support-limited comparisons. Common climate mass is a probability-density overlap, NOT percentage of original observations included, climate distance matched causal counterfactual, or D1 common background availability. Count-weighted regional mean overlap is not pooled whole-range overlap. Do not infer geography effect or explain raw geographic frequency contrast from unequal overlap alone. Both species' native and introduced region contrasts differ substantially in overlap, so native LOO is descriptive context, not a formal matched null. No new significance tests, Part I/main/manuscript changes.
