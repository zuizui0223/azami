# Numerical replay correction and verified marginal endpoints (2026-12-01)

Direct marginal run 46613371326 completed successfully. Artifact 15468644590, 944 bytes, downloaded SHA256 cb338718dd6839f624c2c1671779b563edd9e3b42b52140f46ea4a1242def1d1, matches the GitHub digest. All four planned endpoints are preserved.

| Species | Endpoint | Reference | Comparison | Difference | 95% percentile CI | 97.5% percentile CI | Holm P (low-chroma only) |
|---|---|---:|---:|---:|---|---|---:|
| C. arvense | q90-q10 width, matched ranges | 19.501175 | 21.247900 | 1.746725 | [-3.429662,4.500619] | [-4.750379,4.934160] | NA |
| C. vulgare | q90-q10 width, matched ranges | 34.502965 | 39.495894 | 4.992929 | [0.902725,10.072232] | [0.114996,10.980597] | NA |
| C. arvense | native lower quintile, matched introduced climates | .184361367 | .113460700 | -.070900667 | [-.253666734,-.018255228] | [-.311175835,-.014487894] | .0234375 |
| C. vulgare | native lower quintile, matched introduced climates | .202578688 | .108681227 | -.093897460 | [-.133150786,-.030378212] | [-.137071831,-.026896413] | .0068359375 |

For width the adjusted confidence-interval rule is 97.5% (two species), not a reported P value. The C. vulgare lower bound is only 0.115 C*, so support is marginal under this analysis. Lower-tail comparison raw exact region sign-reversal P=.0234375 and .00341796875, Holm independently checked. The two marginal endpoints are exploratory follow-ups distinct from the conditional curvature estimates, not a measurement of fitness. See frozen analysis lock. The CI is conditional on the frozen matching/observed coverage and bootstrap assumptions.

HV original run 46613371351, job 142524005704, failed its predeclared reduced-budget numerical replay gate for C. vulgare climate before biological resampling. Artifact 15470490502, SHA256 bee8a47975b9a2418dff428700728d1bb641a216b764c8f9d10b2dea3ed29d43 verified locally. Original 5D volume ratio 2.1580658481 reproduced. Reduced-budget five replay ratios 2.0596549405, 1.9529189049, 1.9147401642, 1.9272066616, 2.0939090486; geometric mean 1.9883595765, -7.864% relative to original (exceeds log(1.08) gate). Do not use these values for biological inference. 

Numerical retry restores the original 5D target 100,000 and cap 12,000, retaining the same gates, 199 block draws, seeds, scale, h and coverage. This is a correction of numerical fidelity before inference, not a new ecological analysis, threshold relaxation, or favorable-result search. Other original jobs are not cancelled or altered; if another reduced-budget comparison fails, apply the same original-budget correction with the corresponding original dimensionality. All failed attempts remain in the record. No raw records or identifiers exported. Main and frozen analysis branches unchanged.
