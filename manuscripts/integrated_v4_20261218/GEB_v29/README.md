# GEB v29 visual refinement — working branch

Based on merged GEB v28. Main results are unchanged; no new inferential tests.

- [Fig. 2](Fig2.pdf): descriptive full-pair plot with adjusted coefficient and actual per-bin pair counts. Within-taxon variance retained.
- [Fig. 3](Fig3.pdf): three adopted regional gradients with weighted means of actual partial residuals. All 15 original 1-degree coefficients were reproduced from the 157,822-observation authenticated native cohort; 1-degree support: 63 taxa, 7,117 taxon-cells, 153,843 observations. [Aggregate bins](r2_partial_bins.csv). [Replay run](https://github.com/zuizui0223/azami/actions/runs/50975854882); artifact 17511518974, SHA256 b4e74493ff6c6cdf136b4e9f8d6723798f95ef1096f7a77f4bcf0ab708c4e7fe.
- [Part II replay retry](https://github.com/zuizui0223/azami/actions/runs/50976409119) restores the focal source before computing separate range maps and two-dimensional density-difference grids. No raw records are exported.
- Planned final plots and scoped manuscript caption changes are in build_v29.py. Final main and SI follow verification.
