# V16.5 — endpoint-specific R2 measurement support, executed (2026-12-09 JST)

## Scope and exact recovery
The author asked to proceed with the distinct measurement-support correction after V16.4. No new image retrieval, bandwidth, predictors, taxon expansion, or outcome-dependent selection. Retain 80 eligible accepted taxa, 7183 original regional centers and allocation, 24 fixed draws, original five-variable numerical scales, 32.09923159127022-km Gaussian great-circle kernel, original climate-screened cross-sector masks/pair eligibility, and 499 original-style shared multinomial taxon bootstrap draws. R1 remains unchanged and requires joint three-trait measurement. R2 now allows all original observations with the response's usable domain median and all five climate values. Each endpoint's climate and trait regional medians are computed on the same endpoint-eligible source records. New records may support existing centers; no center is added or redrawn. This is a changed observation-support estimand, not a numerically identical replacement of the old joint sample. Ordinary cell summaries are retained only as a diagnostic comparison.

Authenticated original metadata and measurement archive reconstruction produced 313350 native observations and 217104 with archived measurements. Climate-only handoff run 48152973078, job 147784716608, success; encrypted artifact 16209294545, SHA256 b3650b32855f412590c0291fe421e42ddeaaedb9e5bbe2b53c5770032b00e5f0, verified. AES-GCM and ordered-ID digest validated locally. Missing climate values retained until endpoint eligibility. All original 157822 three-domain observations, identities, 242 taxa and eight measurements reproduced. The original 7183 center coordinates and full-domain Gaussian medians replayed exactly (max error 0). Endpoint-specific signed Cartesian moment calculation passed independent synthetic equivalence checks. All 45 V16.4 reference coefficients and both interval bounds replayed within 1.12e-16. All endpoint centers and all 24 draws qualified; no endpoint-specific pair losses.

## Actual eligible support in the fixed 80 taxa
| Endpoint | Original three-domain observations | Endpoint-eligible | Unique observations covered by existing kernel supports |
|---|---:|---:|---:|
| Angle | 156073 | 168183 | 168135 |
| Chroma | 156073 | 184431 | 184323 |
| Outline | 156073 | 174124 | 174056 |

The previous same-head support was 153496 observations. Eligibility counts are not independent sample sizes. All endpoints retain 7183 allocated centers; median taxon median neighborhood records 19.5, 20.75, 20.75. Across 24 draws, original-domain and endpoint-specific comparison: mean 128.916667 eligible taxon pairs, 7695.333333 dyads, 57.541667 contributing taxa per draw; union of contributing taxa=67, not all 80. Same-head comparison mean 128.208333 pairs and 7580.250 dyads. No new centers for records outside the historical allocation; counts of covered observations refer to the union of all fixed center neighborhoods, not to the subset sampled in a particular draw.

## Results (pointwise conditional 95% taxon-bootstrap intervals)
| Support and representation | Annual precipitation / angle | Precipitation seasonality / chroma |
|---|---|---|
| Joint-complete head, Gaussian | .011948 [-.078413,.107001] | .187585 [.035094,.330302] |
| Original three-domain observations, Gaussian | .021293 [-.081285,.114302] | .175648 [.032152,.317561] |
| Endpoint-specific observations, Gaussian | .033255 [-.061262,.124301] | .150689 [.028746,.262962] |
| Original three-domain observations, ordinary cell | .081979 [-.042577,.190596] | .184838 [.053013,.309682] |
| Endpoint-specific observations, ordinary cell | .074094 [-.050254,.178057] | .163388 [.045805,.267687] |

Paired endpoint-specific minus original-domain Gaussian changes: rain-angle +.011963 [-.003531,.033030], seasonality-chroma -.024960 [-.060330,.018813]. Corresponding ordinary-cell changes -.007885 [-.021864,.011218] and -.021450 [-.049113,.004582]. All four intervals include zero. The observation-level correction does not restore the original rainfall-angle support under the unified target, although seasonality/chroma remains positive. The original V14.3 result still holds for its exact historical design/inference, not all alternative regional estimands. Do not choose the main representation based on the interval sign, or conduct more bandwidth/threshold/weight/eligibility searches to recover significance. No evidence of absence or an independently established causal attenuation mechanism. R1, Part II and manuscript unchanged. This completes the endpoint-support correction; the independent image reference audit remains paused at author's request.

## Reproducibility
Executed aggregate-only archive azami_v165_endpoint_specific_R2.zip (54261 bytes; SHA256 2a0d5ad3a011898ee24e755c018f5053d1fc6b92b518ded708c78194ffbf038c), CRC verified, 18 members. All 75 coefficients, 30 paired differences, 360 draw-support rows, 3 endpoint-support rows, receipt, code and prior aggregate reference. Main script SHA256 0ca55e23ae9fcff0e43ba75a597daa60beb65da0364a9db4510af12c236b61ff. Requires previously authenticated private original metadata/measurements, climate array and local decryption key, and exact V15.7 prepared data; these are not included. No source rows, coordinates, identifiers, images, keys or prepared private matrices exported.
