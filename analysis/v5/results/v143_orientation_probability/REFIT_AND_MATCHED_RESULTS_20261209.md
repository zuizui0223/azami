# Orientation-state probability: refit and observed wet/dry results (2026-12-09 JST)

Both pre-fixed analyses completed. These are complementary estimands on the same original native observations, not independent replication.

## 1. Training-plus-evaluation uncertainty

Run [48246122310](https://github.com/zuizui0223/azami/actions/runs/48246122310), commit a2605212c18d7db064a9d7940e4e369f5fad2cea, summary job 148120074614. Downloaded summary artifact 16257848272, 8834 bytes, SHA256 47264d72fbabe07ad39b44a4df2e55a249dde0dfe409125adb454d596058f78a, independently matched and CRC passed. All 600 unique fold certificates valid (3 baselines + 597 weighted refits); maximum objective gap per record 9.9194207e-5. All 199 shared replicates valid and all 20 baseline derivatives reproduced with maximum error 1.8041e-16. No new p-values; intervals are conditional training-plus-evaluation cluster multiplier sensitivity, not calibrated coverage.

| Weight | Level | Annual rain derivative (probability points per native SD) | Refit interval |
|---|---|---:|---:|
| equal taxon | within | +2.0117 | [-0.4466, +3.8929] |
| equal taxon | among | +1.6887 | [+0.2613, +5.0654] |
| record | within | +1.8103 | [-0.3650, +4.8845] |
| record | among | +1.8093 | [-0.2684, +4.9366] |

Among-taxon equal-taxon interval excludes zero, but the record-weighted counterpart does not; within-taxon intervals cross zero under both weights. Do not claim robust within-taxon effect, independent confirmation or weighting-invariant among effect. All ten terms and both weights retained. Equal-taxon among radiation +.0178630 [.00463095,.03291337] and temperature seasonality -.0325844 [-.0456674,-.00642336] also exclude zero, as do the corresponding record-weighted intervals. Original predictive comparison remains unsupported. Raw climate collinearity small for rainfall, but climate/hierarchy/space entanglement remains.

## 2. Non-slope observed wet/dry contrast

Initial run 48248851345 stopped in a synthetic exact-equality test before real-data access. Corrected only test tolerance (1e-12); unchanged analysis. Successful [48250602607](https://github.com/zuizui0223/azami/actions/runs/48250602607), commit 25760ccec9c020165e3f3b29faad097f7af30245, job 148119749411. Artifact 16258409413, 1797 bytes, SHA256 89b182af62c91f1549856d967d6595fc057643f4b1dab9bcc9ce19f10db05ecb independently matched and CRC passed. Design gate passed. 53 taxa, 3871 disjoint matched pairs / 7805 observations, 31 blocks and 16 taxonomic clusters; 28 positive, 20 negative, 5 tied taxon contrasts. Median geographic separation 8.76 km, median rain difference 55 mm, 90th percentile 287 mm; 5.16% of wet/dry candidate sites among qualifying taxa retained. All four average signed climate imbalances <=.06536 native SD. Equal-taxon dry 28.9173%, wet 30.1784%, difference +1.2611 pp [-3.3881,+8.8171]; equal-pair +.4758 pp [-2.7120,+2.9062]. Both intervals cross zero. Matched result pertains to local relative rainfall contrasts with small rain separations and limited overlap; not a full range-scale or population-wide causal effect. No claim of absence or frequency equivalence.

## 3. Decision

V14.3 regional median-angle cline remains the historical exploratory association, with its known geographical and multiplicity limitations. PR197 probability gradient is a distinct positive descriptive result, not a demonstration that wetter environments universally increase downward orientation. The matched direct comparison gives the same point direction but does not establish a nonzero within-taxon probability contrast. No selective weighting, threshold, geography caliper, predictor or model search; no more variants under this locked scope. Separate species-level sorting, local observed frequency and angle clines. All results use photographic angles rather than validated gravity orientation. No genetic inference, no main/manuscript/Part II changes. Independent photo measurement and better geographical support remain outstanding.

Adjacent CSV files are log-precision copies of all reported refit and matched rows; full aggregate artifacts retain certificates and receipt.
