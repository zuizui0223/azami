# Verified exact-cohort date and recent repeat-sampling support (2026-12-10 JST)

Design 538834e074fc66efacf009b0c794695eb3624228, implementation ccf842dba323b576c25c4bbf37855b65b43e08f2, execution 62bcc7bb82bbb68e0d1e33924b6c3da77a0d6853. Run 48480786463 both species SUCCESS. Actual aggregate ZIPs locally downloaded and checked:
- CA 16370797548 SHA256 6aad67e9de4acd1dee2777be11a440eac2f64faef0465d25183827685ae9a8f4.
- CV 16369992775 SHA256 df5adf6e63db09dff87c921a3204ec08f5bedff86ceefcb5c4b871ea3ce88d43.
All eight ZIP members pass CRC. Read 4 date summary, 48 annual count and 28 temporal support rows. Exact original counts, date partitions, annual count totals, and nested support/observer/region/block counts checked independently. No trait effects, history join, or independent capture-date authentication.

## Exact current raw cohort dates
| Species/range | Records | Valid strict YYYY-MM-DD strings | Earliest/latest reported year | p05/median/p95 | Unique years |
|---|---:|---:|---|---|---:|
| CA native |45875|45875|1899/2026|2019/2023/2025|32|
| CA introduced |40577|40577|1974/2026|2018/2023/2025|35|
| CV native |30560|30560|1989/2026|2019/2023/2025|32|
| CV introduced |44077|44077|1970/2026|2017/2022/2025|38|

No missing/unparsed or non-day-formatted dates. Metadata day format is not proof of historical capture date. 2026 excluded from the two-window comparison because July snapshot is incomplete. Historical annual CHELSA normals are not observed weather in each year.

## Recent temporal comparison support (no outcome examined)
Fixed 2018–2021 vs 2022–2025. Same TDWG3 region, same calendar month, symmetric raw coordinate nearest opposite period <=100km. Minimum 20 records and 8 observers per period/stratum. Split sensitivity further requires all four period/observer-half arms with that support and opposite-period opposite-observer-half proximity.

| Species/range | All two-window early/late | Minimum support early/late | Shared regions/blocks; strata | Split support early/late | Split shared regions/blocks; strata |
|---|---|---|---|---|---|
| CA native |13752/29662|12327/24935|27/10;104|10450/20533|19/9;53|
| CA introduced |13182/24868|11454/20978|35/9;115|9848/17927|24/7;70|
| CV native |9088/19344|7732/15262|25/9;81|6214/11736|16/9;38|
| CV introduced |15260/25037|12230/18544|39/14;139|9761/14396|26/11;67|

Total two-window 150193; minimum support 123462 (82.20% of window; 76.64% of entire source); stricter split support 100865 (67.16% of window; 62.61% of entire source). Minimum support retains 74.1–89.6% of each range-period denominator; split 57.5–76.0%. CA introduced strict split shared blocks 7, below historical 8-block interval convention: retain descriptive only if that rule is used. The temporal support is not an equal-sample, exact site, exact climate or individual panel. Repeat observers occur in both periods (minimum support 1238/1359/945/1327; strict split 1008/1136/705/1065), so for primary comparisons control observer weighting; opposite-half sensitivity compares disjoint observers across periods, not across every contrast. No observation is counted as a known repeated individual.

## Decision
Recent spatial/seasonal matched temporal comparison is feasible, unlike a centennial phenotype trajectory from these contemporary photos. Do not combine dates with FirstRecords until history/authority/scale mismatches in PART2_FIRST_RECORDS_AUTHORITY_AUDIT_20261210.md are resolved. One distinct fixed descriptive temporal extension is justified; compare phenotype distributions through recent years on matched supports, and distinguish fixed climatic-norm occupancy from genuine weather. This does not reopen annual climate prediction or the R3/R4 main lock. No causal/genetic inference or automatic historical age regression. Keep all older and recent nulls. Main, original figures and author-only manuscript unchanged.
