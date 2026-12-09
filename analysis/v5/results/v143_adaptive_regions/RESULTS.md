# Verified adaptive-region R2 result (2026-12-09 JST)

[Run 48260084283](https://github.com/zuizui0223/azami/actions/runs/48260084283) completed all steps. Aggregate artifact 16262217691, 3560 bytes; downloaded SHA256 fdbbafc0d98f81dd9580129b7c3d1909396e83822dfb3429fb1c4cf7657f363e matches API, CRC passed, six members. Independently checked all 15 unique endpoint keys, three converged fits, 30 interval endpoints (max arithmetic difference 0), scale/record sums and exclusions. Adjacent tables are log-precision copies, not independent fits.

## Support

157822 observations / 242 candidate taxa; 6716 replicated leaves / 150875 records / 158 taxa before taxon eligibility; 6521 leaves / 147261 records / 55 taxa after eligibility (93.31% of source records, 22.73% of candidate taxa). 46 taxa mapped to known sections. All 24 draws qualified; 63.9167 eligible cross-sector pairs per draw, 41 taxa represented in at least one qualified pair. Excluded 6947 records for regional support and 3614 for taxon support. Median observed-point radius 28.826 km (IQR 13.376–50.776); median projected side 64 km (IQR 32–64); median records 13 (8–25), observers 9 (6–16). Distinct observers do not establish independent biological samples.

| Side km | Regions | Records |
|---:|---:|---:|
|1|20|271|
|2|42|407|
|4|241|3405|
|8|409|7494|
|16|814|14522|
|32|1563|34979|
|64|2133|51400|
|128|1299|34783|

## Results and decision

| Focal relation | Historical 1° beta [pointwise model 95%] | Historical 5° | Adaptive |
|---|---|---|---|
| Rain–angle | .117 [.005,.229] | .183 [.001,.365] | .094049 [-.070714,.258813] |
| BIO15–chroma | .206 [.090,.322] | .226 [.063,.389] | .191385 [.001569,.381201] |
| Radiation–chroma | -.091 [-.247,.065] | -.123 [-.327,.081] | .124735 [-.125547,.375016] |
| Radiation–angle | -.190 [-.343,-.037] | -.045 [-.266,.175] | .136087 [-.129834,.402007] |

Only BIO15–chroma excludes zero (1/15 pointwise intervals). No new multiplicity-adjusted test or causal claim. Rain–angle retains positive point direction, not pointwise support. Radiation–chroma changes point direction but both designs are uncertain. All three covariance fits converged from both starts, outline one boundary parameter. New support and taxon roster, standardization, and section labels differ from historical; do not read coefficient differences as isolated aggregation effects or independent replication. No new scale/threshold/variable search to recover rain–angle support. Keep adaptive result as sensitivity, retain frozen V14.3 and historical Holm30=0/30. Source measurement validation and cross-taxon/observer dependence remain limitations. R1/R3/R4, main and manuscript untouched.
