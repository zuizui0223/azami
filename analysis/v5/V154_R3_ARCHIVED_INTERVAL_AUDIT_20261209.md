# V15.4 original R3 uncertainty preservation audit — 2026-12-09

Run 48138942606: original Part I 7 tables/240 rows replay PASS including identical original permutation P and Holm corrections; marginal 4 rows replay PASS with exact P/Holm; conditional curves 5 tables/1468 rows replay PASS; aggregate verifier 19 tables/1751 rows PASS. Hypervolume fresh point refit job was still installing the R dependencies at this checkpoint. Do not declare that job successful until verified.

An independent local aggregate-only audit downloaded the four checksum-pinned original Gaussian bootstrap artifacts 15473340966, 15473695626, 15473466510, 15482492803. SHA-256/ZIP CRC/member checks passed. Recomputed 8 interval rows from 796 unique successful draws (199 per original comparison); all 40 quantiles matched original artifact interval summaries within 6.3e-15. All 8 point estimates matched original.csv to 1e-12. Original numerical-replay ratios and 64 native-heldout benchmark rows also checked. No new bootstrap model refit. The companion CI adds byte-pinned frozen manuscript interval CSV comparison and exports only recomputed aggregate tables and a receipt. It is not a replacement model and does not modify the in-progress V15.4 main gate.

| Original result | Estimate | 97.5% interval | Decision |
|---|---:|---:|---|
| C. arvense novel trait-space shared fraction | .983080368250809 | [.933868205292578,.991435305508842] | majority threshold .5 passed |
| C. vulgare novel trait-space shared fraction | .815295815295815 | [.731370833333333,.919933058331962] | majority threshold .5 passed |
| C. arvense raw climate volume ratio | .911607869842570 | [.493580170757884,1.70783763569823] | interval includes 1 |
| C. vulgare raw climate volume ratio | 2.15806584811465 | [1.07258515984249,3.46621520057307] | expansion criterion passed |

R3 original uncertainty is retained as archived conditional block-resampling evidence, not independent reproduction of all 796 stochastic fits. Original methods and limitations remain: no equivalence or causal genetic claim. Original negative/null findings, V14.4–V15.3 sensitivities and original manuscript unchanged. No choice of new bandwidth, weights, thresholds or inference based on significance. Next statistical-method refinement must be independently justified and must retain a complete reference-vs-candidate ledger even for lost statistical support.
