# PR228 — verified continuous phenotype-associated climatic niche partition (2026-12-10 JST)

Design d8340c6d; implementation 5047d9c8; execution 013d967a9f340518911ab8f168ebd6495f57507e; run 48468719709 both species SUCCESS. The actual downloaded aggregate ZIP bytes were independently checked locally:
- CA 16364883274 SHA256 fbaa45d2d75838adc94c1170ef7c4371c5683456a2cd158d77e97cfe2522db6c
- CV 16365221121 SHA256 6c23d3d39c8289a692f70cf1e2690a6d317ef0ab3e2f4e9df62a9f1c9f0eb1fe
All 16 members CRC pass. 216 effects, 8 record-support, 12 pair-support, 8 decomposition, 64 anchor-support, 68 HDR and 16 geometry-summary rows. Independent local Python audit passed both archives: exact SHA256 and source counts, row-count receipts, unique aggregate keys, support nesting and pair roster counts, all 399-draw interval gates, MC difference identities, distance reduction and kernel gain identities in both numerical replicates and pooled estimates, weighted all-pair identities, observed/null total variance identities, anchor mass and eligibility, volume ratios and Jaccard identities, MC stability gates and mass-weighted geometry summary reconstruction. This was a separate aggregate audit, not a re-fit or execution of the exact repository verifier ddff6ca5; protected data were not opened. The repository verifier remains available.

## Support
| Species/range | Source records | Supported records | Geographic blocks | Same-block pairs | Between-block ordered pairs |
|---|---:|---:|---:|---:|---:|
| CA native | 45875 | 45786 | 16 | 16 | 240 |
| CA introduced | 40577 | 40520 | 11 | 11 | 110 |
| CV native | 30560 | 30548 | 11 | 11 | 110 |
| CV introduced | 44077 | 43904 | 20 | 20 | 380 |
160758/161089 records (99.79%) retained. All eligible block pairs pass the prespecified joint bandwidth/MC pair ESS gate (minimum 982.57). The effective pair count refers to numerical importance weights, not independent biological observations.

## Primary continuous pair estimates
Equal block-pair weighting; positive distance reduction fraction or kernel gain denotes greater climate resemblance among phenotypically similar records, conditional on fixed geographic pair composition. Intervals are conditional spatial-block multiplier intervals (399 draws), not independent-population replication. hT=.5 native SD, all five annual climate axes and three continuous image marks.
| Species/range | Same-block distance reduction [95% interval] | Between-block distance reduction [95% interval] | Same-block climate-kernel gain [95% interval] | Between-block climate-kernel gain [95% interval] |
|---|---|---|---|---|
| CA native | .013433 [-.049907,.059936] | -.002537 [-.028025,.017397] | .010753 [.000168,.028447] | -.000939 [-.002302,.000026] |
| CA introduced | -.002374 [-.059678,.044799] | -.024192 [-.048246,.000969] | .009742 [-.006785,.030546] | -.000222 [-.001155,.000596] |
| CV native | -.021824 [-.118197,.046316] | -.017976 [-.066700,.029234] | -.002358 [-.007131,.001663] | -.000111 [-.001324,.001145] |
| CV introduced | .030711 [-.016429,.092670] | .008539 [-.008773,.032476] | .001424 [-.025497,.020389] | -.000144 [-.000642,.000306] |

All 8 primary distance reduction intervals include zero. Seven of eight primary climate-kernel gain intervals include zero; CA native same-block weak positive does not persist with bandwidth 1 (gain .002551 [-.001124,.006930]). At hT=1, CA introduced between-block distance reduction -.013488 [-.028332,-.000443] and CA native between-block climate-kernel gain -.000536 [-.001283,-.000101] are negative, not evidence of positive sorting; retain rather than selectively reporting. Across four domains, primary and sensitivity local/between distance reduction estimates range -.024192 to .030711. CV native same-block h=.5 distance reduction has independent MC absolute difference .052431; the small effects must not be overinterpreted. No multiplicity-adjusted findings, no equivalence testing, no formal native–introduced difference test. Wide intervals do not exclude all meaningful sorting.

## Secondary soft-anchor variance partition
Two observer halves, eight fixed native-sampled phenotype anchors, continuous normalized responsibilities (not eight biological morphs).
| Species/range | Observed between fraction h0/h1 | Block-only between fraction h0/h1 | Excess fraction h0/h1 |
|---|---|---|---|
| CA native | .017149/.025854 | .015603/.021368 | .001546/.004486 |
| CA introduced | .010156/.011535 | .008072/.004328 | .002084/.007207 |
| CV native | .008941/.005074 | .003908/.002126 | .005033/.002948 |
| CV introduced | .006521/.010431 | .005229/.008255 | .001292/.002175 |

Observed within-anchor variance 97.4146–99.4926%; observed excess above block-independence only 0.1292–0.7207 percentage points. These descriptive fractions quantify the smoothed auxiliary anchor partition, not exact continuous conditional variance, individually measured niche breadth or functional redundancy. Eight positive excesses are not independent tests. Broad responsibilities and image measurement error could attenuate the partition; no calibration of equivalence or causal mechanism.

## Conditional climatic HDR geometry
Equal means over two observer halves and two MC replicates of anchor-mass-weighted supported-anchor summaries (own-range climate marginal as denominator; no shared environmental background across ranges).
| Species/range | Supported anchors / 8 | Mean supported anchor mass | Conditional/whole-range volume | Density overlap | Jaccard |
|---|---:|---:|---:|---:|---:|
| CA native | 3 | .614042 | .893987 | .871804 | .788447 |
| CA introduced | 3 | .407264 | .971135 | .876877 | .799086 |
| CV native | 6 | .951753 | .932078 | .881799 | .779486 |
| CV introduced | 5 | .897842 | .930169 | .823671 | .764351 |

All 68 HDR rows pass numerical stability gates; the four-domain aggregate ranges refer to supported anchors only. CA introduced represents only ~41% of anchor mass, so do not generalize its geometry to the full phenotype repertoire. MC stability does not quantify ecological uncertainty; ratios near 1 are not proof of equal niches. Different available climates, scale, smoothing and measurement processes remain.

## Disposition
The observed data support a restricted descriptive statement: the measured continuous phenotypes show broad shared observed annual-climate distributions, little climate segregation under the tested geographic pair/soft-anchor methods, and no consistent positive distance-reduction signal. This is compatible with realized climatic overlap, but not a demonstration of functional redundancy, absence of environmental effects, individual specialization, selection, establishment advantage, or a change caused by introduction. A negative or non-significant association is not equivalence. The conditional HDR geometry is supportive descriptive context only. Do not extend the annual climate-only model search or tune the anchor/bandwidth/thresholds to recover a positive result; preserve all prior R3/R4, PR225/226 forecast outcomes and PR227 common-support failure. The new evidence concerns observed marks, not a demographic SDM or independent study. Keep PR228 as secondary/exploratory support; integrate the bounded environmental–phenotypic distinction only after reviewing locked R3/R4 and competing evidence. No main/manuscript changes.
