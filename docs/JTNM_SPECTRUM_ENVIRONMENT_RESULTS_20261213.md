# JTNM stage 7 — environmental support and regional direction spectra (2026-12-13 JST)

Original S2 restoration remains blocked by previously recorded HTTP403; no retry, alternative access, credential change or raw fit. Actual PR275 artifact16521611444 SHA256 3171e4ab5f477b0c6c309202c0da1122873432323dfb9950a15acd45b75534d3 and PR277 artifact16599944000 SHA256 cfbf51f619d6ed1c0ae36764a01cca6b74b7885e8758046f37297446405d0570; 18 member CRCs pass. Exact 38 component descriptors and 912 partial regression rows agree across archives. Join all 26 introduced supported component-grain memberships, both original fitted weights, 52 component-weight rows and 780 mean coefficients; pairwise climate and trait moment replay max error1.1102230246251565e-15. Same original161089 S2 observations, not independent data or new empirical inference.

## Estimands
All 15 mean partial slopes, three traits × five climate axes. Fixed 500km primary and 250/1000km sensitivities. B original native-standardized slopes; B_L = B × local predictor SD / local outcome SD. After seeing B vs B_L, explicitly retrospective sensitivity B_E = B × local predictor SD, retaining original outcome units, and all-axis leave-one-component summaries. These are unit changes, not measurement-error correction, independent explained variance, unique climate importance or causal contribution. Holding other correlated predictors fixed for a marginal 1SD change may be unsupported. Compute Q/M/H under equal component weighting, Q_j by all five axes, 1-cosine direction distance and Euclidean coefficient distance. Climate pair contrasts are native-standardized five-coordinate means, five local SDs, and original annual PC3 TV at500km. Descriptive rank rho and all component omissions, no p-values or treating pairs/grains as independent.

## Coefficient amplification and scale
CV 500km record: North America condition14.214, norm B .114576 -> B_L .149047; Australia .246531 -> .151149; Southern Africa .259360 -> .173352; North Andes condition322.503, 1.029543 -> .150700; Central Andes condition248.551, 2.507701 -> .380054; Uruguay condition266.289, 2.341924 -> .684047. CV all6 grain/weight settings raw norm vs design condition rho+.70 to+.90, record count -.943 to-.70, local norm vs condition +.20 to+.429. Local/native Q ratio .054738–.098954; different units, not fraction of bias removed. H/Q after local scaling .786570–.825364. All individual slope signs unchanged. No coefficient sampling errors in aggregate.

## Axis ranking
CV 500km equal components:
| Axis | B record | B observer | B_E record | B_E observer | B_L record | B_L observer |
|---|---:|---:|---:|---:|---:|---:|---:|
| BIO12 | .061363 | .057490 | .143107 | .148097 | .157199 | .150478 |
| BIO1 | .142083 | .077855 | .173329 | .115234 | .172274 | .123067 |
| BIO4 | .594564 | .517149 | .131466 | .116770 | .121898 | .117447 |
| BIO15 | .093089 | .093855 | .475414 | .469885 | .470879 | .458637 |
| RSDS | .108901 | .253651 | .076684 | .150014 | .077750 | .150371 |

BIO4 leads raw B 4/6 full CV settings (others BIO1 or RSDS), BIO15 leads none. BIO15 leads B_E and B_L 6/6, respective shares .469885–.498097 and .458637–.491532. BIO15 leads31/34 B_E and30/34 B_L leave-one-component settings. Not independent hypothesis tests. Rank shift does not require outcome rescaling. BIO15 is a candidate descriptor of local-gradient-scaled mean associations, not proven moderator of directions, nor independent explained variance. Prior BIO15 occupied climate breadth result is a distinct estimand.

## Climate versus direction
CV six components, 15 nonindependent pairs at500km; record/observer rank rho:
| Climate contrast | B direction | B_L direction | B vector distance | B_L vector distance |
|---|---|---|---|---|
| Mean distance | +.1143/+.2071 | -.2107/-.2286 | +.6321/+.3821 | +.3179/+.2393 |
| SD distance | -.1786/-.3214 | -.4500/-.5357 | -.2464/-.1250 | -.0750/-.1750 |
| Annual TV | +.0607/+.1036 | -.3143/-.4000 | +.5179/+.3429 | +.2571/+.1393 |

Raw mean-distance/direction rho omission range crosses zero all6 CV settings. Local SD-distance/direction rho negative all6 and all corresponding one-component omissions, partly algebraically coupled through SD rescaling; no evidence for biological convergence. CA three introduced components, no leave-one rho possible. Previous PR276 0/426 five-axis common-support gates pass. Cannot infer common causal reaction norms. No new moderator search on these few components. PR278 uncertainty results not yet verified as complete at check.

## Audit and disposition
98 pair rows,144 summaries,624 omission rows,960 axis rows/192 axis summaries. Ten CSVs plus receipt byte-identical across two complete executions. Independent axis regrouping max Q error8.881784197001252e-16, fraction error5.551115123125783e-16. Local source SHA256 1a6bd355d5b849dfd3476439b07c0cff3992b0389ac8eac020094d67788caa2b; sensitivity da56aaf4326c5c8cc615070accf93d284143cde764ba5e1accbf8f7fcfc81d87. Companion ZIP 1aad26e2a7d99636c0123a13a3d7f758223030637445697e64eff07bc422aba0,18 CRC-verified members, both actual aggregates, full scripts and results. Reproduce: python jtnm_spectrum_environment_20261213.py INPUT_DIR OUTPUT_DIR; python jtnm_spectrum_axis_sensitivity_20261213.py OUTPUT_DIR. Scope is mean slopes, not tail frequencies/new rank estimates. Next gate is actual authorized S2, comparable conditional predictor support, slope uncertainty with independent observer panels and residual spatial dependence. Part I, main, locked R3/R4 and manuscript unchanged; no new workflow.