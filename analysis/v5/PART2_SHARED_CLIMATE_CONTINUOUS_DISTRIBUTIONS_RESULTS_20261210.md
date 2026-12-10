# PR227 — verified direct shared-climate comparison: insufficient support (2026-12-10 JST)

Fixed design e4cf2e78; execution 340ded60cdc234ac921f3b64e4f34d7b81136e80. Run 48467489913: both species SUCCESS. Actual downloaded ZIPs SHA256 and CRC independently checked:
- CA 16364522249: 72b6a8228a24ddde260ecca922c8065b2d45097271b96b524ff42f48d4e936d4
- CV 16364985475: 13a279cd2987bc2dc644899cc23e92e6ce1816f423ba2b0503a2bca88b8dbb66
228 effect rows, 16 support rows, 72 HDR rows, 4 diagnostics rows; unique output keys, source counts, support nesting, finite point estimates, Jaccard identities and probability bounds, signed mean/variance trace and local-minus-pooled identities checked from downloaded aggregates. Synthetic tests and authenticated source restoration both succeeded. The new standalone verifier (69cc30d3) is available; this local audit used independent Python checks, not a rerun of the empirical analysis. Exact private stratum weights are checked inside the original runner; aggregate tables do not permit reconstruction.

## Primary support and balance
| Species/grid | Occupied five-axis strata | Passed four-group gate | Common strata | Native/introduced supported records | Native/introduced supported blocks | Balance/interval gate |
|---|---:|---:|---:|---:|---:|---|
| CA primary | 1968 | 1 | 1 | 66/96 | 3/3 | fail/fail |
| CA shifted | 1995 | 0 | 0 | 0/0 | 0/0 | unavailable/fail |
| CV primary | 4573 | 0 | 0 | 0/0 | 0/0 | unavailable/fail |
| CV shifted | 4589 | 0 | 0 | 0/0 | 0/0 | unavailable/fail |

Source totals CA native/introduced 45875/40577, CV 30560/44077. CA retained 162/86452 records (0.1874%); native 66/45875 (0.1439%), introduced 96/40577 (0.2366%). Original group-weight mass retained CA native halves 0.003216/0.003073, introduced halves 0.001207/0.002401. Effective number of strata 1. Within-stratum RMS .163402 <=.25, but pooled max absolute climate mean difference .260702 >.10, so even the retained stratum fails fixed climate balance. Minimum 3 strata and 8 blocks in each range not reached, hence no intervals for matched or unmatched effects under design. Shifted grid no support. CV fails before geographic-block gate on both grids. No post hoc relaxation, coarser grid, axis selection or reweighting rescue.

## Descriptive context, not primary inference
CA primary retained stratum: signed cross-half joint MMD2 .044874, climate MMD2 .295297; mean angle/chroma/outline shifts -.404507/+.013918/-.101877 native SD. One stratum means common restricted, standardized pooled and local estimates identical by construction. Residual climate imbalance and small sample mean no valid climate-adjusted inference. Negative marginal cross-half products are possible and are not negative true distances. All 72 HDR rows pass pilot MC gates, but MC stability does not establish ecological or sampling robustness. CA supported trait density overlap across ranges .50161/.31478 in halves; within-native halves .41489 and within-introduced halves .47079. These poorly replicated descriptive estimates are not evidence for trait differentiation.

Unmatched primary descriptive mean density overlap over two observer halves and two MC seeds: CA climate .48585, traits .80707, joint .36139; CV climate .28193, traits .86003, joint .19325. Shifted grid repeats the same full data with different MC seed, not independent replication. Prior PR225 uses distinct block/fold weighting and remains preserved. Do not use these differences across dimensions as tests or infer historical selection.

## Decision and continuation
The proposed strict direct comparison is not identified at useful spatial/observer replication under the fixed five-axis .5-SD partition. This is a **support failure**, not an absence of overlapping climates, evidence that native and introduced trait distributions are equal, or evidence of climate-independent differences. Stop this branch of direct exact-coarsened matching rather than tuning after seeing data. PR225/226 remain restricted predictive evidence; original R3/R4 retained. PR224 tests a distinct two-sided donor-based frequency composition estimand and should be reviewed on its own design before any new continuous extension. Do not present unstandardized overlap as climate-adjusted. A future independent sampling design or independently justified environmental metric could address the missing shared support, but no new model is selected here. No main/manuscript changes.
