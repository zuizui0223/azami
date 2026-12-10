# Regional direction checkpoint while simple regional TPD atlas runs — 2026-12-10 JST

Author requests simplification and continuation. Main line remains the one common-native-reference regional atlas, run 48447547976. Current check: initial synthetic tests passed, public bee source validation in progress; no atlas result/artifact yet. Do not launch another model or rerun the failed local boundary workflow.

Reopened actual /mnt/data/github-actions-artifact-16351451381.zip (previous completed 48438487731), independently verified SHA256 6d5315c64419f006e0e40426019db74bd7466f0cdee466c5e8dc29d26f5c1fc7 and ZIP CRC. Read mean_profiles.csv, context.csv and support.csv. Use CV, flowering, own support, all climate classes, hex_observer, observed_minus_donor only. This is the already computed signed mean residual from *climate-matched native donors on mapped support*, not whole-native TPD difference, and not a newly fitted model. Keep all 3 traits. TDWG labels recovered from native_introduced_opportunity.py CONTINENTS. 

| TDWG1 region | evaluated records / blocks / hexes | chroma | angle | outline | taxonomic Simpson turnover | phylogenetic Simpson turnover |
|---|---:|---:|---:|---:|---:|---:|
| Africa | 1101/6/24 | -.113246 | -.061165 | +.024218 | .949825 | .588191 |
| Asia temperate | 21/3/3 | -.710798 | +.066686 | +.247199 | .821175 | .401108 |
| Australasia | 3176/4/38 | -.194437 | +.035577 | -.079845 | .975622 | .708280 |
| Pacific | 72/1/2 | -.091939 | +.054193 | -.056065 | .969279 | .485360 |
| North America | 34403/11/209 | +.169713 | -.003685 | -.040302 | .874245 | .485064 |
| South America | 1624/3/23 | +.039158 | -.030989 | +.085922 | .977164 | .686678 |

Only North America meets region-level >=8-block interval gate; other region means descriptive. South America positive chroma despite high bee turnover; Australasia negative. This is not a formal test of the relation. Do not infer direct cause from these means; no hemisphere interaction tested here. Both directions preserved.

| Scope | records / blocks / hexes | chroma mean residual [conditional 95% block interval] | angle | outline |
|---|---:|---:|---:|---:|
| all |40397/28/299|+.080093 [-.083989,.145947]|-.004316 [-.037820,.039063]|-.027660 [-.071482,.013237]|
| north |35091/19/226|+.139920 [.018684,.193138]|-.006631 [-.040700,.055165]|-.025803 [-.085903,.025554]|
| south |5306/10/74|-.104092 [-.168660,-.007821]|+.003039 [-.072050,.069996]|-.032869 [-.076521,.050817]|

Chroma is photographic CIELAB, not calibrated pigment; no direct contrast of hemispheres and no selection of an endpoint for a new test. CA analogous output only 341 evaluated, 2 north and 339 south, North America held-out training gate failed; cannot compare species or estimate general CA directional response from that model. Prior no-predictive-gain result remains.

Next: read the new whole-native-reference atlas when complete, compare full TPD overlap and signed mean/SD/correlation differences by TDWG3 and TDWG1 with coverage, assess numerical diagnostics and descriptive scatterplots. No new workflow until atlas results available. Keep the two estimands and original R3/R4 separate. Main/manuscript unchanged.
