# JTNM stage 9 — mean, directional tails, and center-versus-tail probability (2026-12-13)

## Scope and method
Original S2 raw data access remains blocked by the recorded HTTP403; no new attempt or alternate access. Reused actual PR275/277 archives with SHA256 and all 18 CRCs checked, exact stage-8 500 km record-weight covariance matrices, all 12 supported components (CA native3/introduced3; CV introduced6; CV native remains gated). Same 161089 source records, no new fit. Archived linear probability slopes for the low/middle/high states (native q20/q80) sum to zero. With p their observed proportions, covariance of the one-hot outcome is diag(p)-pp'. D=(high-low)/sqrt(2) measures directional frequency difference and C=(2middle-low-high)/sqrt(6) central-vs-tail redistribution. Orthonormal D/C preserve total observed and fitted probability trace. The probabilities refer to recorded phenotypes; no actual selection, physiological tolerance, genetic inference or conditional variance estimate. The fitted mean and fitted D/C are linear indices in the same five climate coordinates. Decompose each fitted contrast into its projection onto the fitted mean index and an orthogonal residual under the local covariance. Orthogonal share is relative to fitted signal, not observed trait variability, causal effect, or a test of fixed conditional-mean distributional change. Shapley all 32 subsets, all five axes, both aggregation weights and all single-component omissions.

## CV introduced, all three traits
| Weight | Mean fitted/observed trace | Probability trace ratio | D fitted/observed | C fitted/observed | D perpendicular share | C perpendicular share | All probability perpendicular share |
|---|---:|---:|---:|---:|---:|---:|---:|
| Equal regions | .015974 | .018193 | .017684 | .018471 | .168916 | .718803 | .530141 |
| Record count | .004541 | .002837 | .003586 | .002418 | .051621 | .629571 | .367352 |

Equal region C perpendicular share by module: chroma .773136, angle .569850, outline .928101. Across all six single-component omissions equal C perpendicular share .709346–.796753; record-count .610479–.775271. Uruguay has 110 records and supplies .742377 of equal-weight probability fitted energy. Omitting it decreases total probability fitted/observed ratio .018193→.005609, perpendicular probability share .530141→.348239, but C perpendicular share .718803→.796753. Do not promote large relative shares of tiny fitted signals to substantial biological effects. CA introduced equal vs record-count probability ratio .012905/.001397 and C perpendicular .667946/.595844. No range or species inference, coefficient error still unresolved.

## Axis attribution
CV introduced equal component weights:
| Axis | Mean | D | C | Total probability |
|---|---:|---:|---:|---:|
| BIO12 | .249527 | .188776 | .091746 | .125036 |
| BIO1 | .172860 | .208060 | .268699 | .247894 |
| BIO4 | .221264 | .198821 | .278296 | .251029 |
| BIO15 | .252044 | .258875 | .184159 | .209794 |
| RSDS | .104305 | .145467 | .177099 | .166246 |
CV record-count BIO15 first mean (.293500), D (.286109), total probability (.270246); RSDS first C (.285186), BIO15 second (.257072). Across six single-component omissions BIO15 first D 5/6 each weight, BIO4 first C 5/6 equal, RSDS first C 5/6 record count. CA record-count BIO4 leads all four endpoints; equal-region rankings heterogeneous. No unique environmental driver established. Pair cosine under common covariance H retained for all 21 pairs x3 traits x3 endpoints, not independent comparisons. No new common-support match or dependence inference. Preserve earlier five-axis support failures.

## Reproducibility
144 component endpoints, 720 axis energies, 480 summary rows, 2400 axis summaries, 189 pair rows, 1177 checks (maximum error 1.565558793714672e-11); 100 source-free cases included. All six CSVs and receipt reproduced byte-identically. Separate Cholesky projection audit and grouped attribution checks: 552 checks, maximum error 4.440892098500626e-16. Script SHA256 e73bf3ff0d0dbc1681e08952e3114bd22e7ccf18b2478a05aa86b558a3fcf3d8, summary 68fa57c018a3a0fea2a9a226da66950e7fd29e44c5c816afb86341d80c964822, axis summary 5ef14f545e0c027f244eebb9cfdb9d3128bb583fbae4ae67a3bdf69b7b9b3658. Companion ZIP SHA256 1daea2977219598bcfdb0c6ae286ae7d07d5053e766a5a6dc220700aa49dcfc1, 18 CRC-verified members, source code, design, complete results, both original aggregate archives and recovered covariance. Run original covariance script first or use included verified covariance CSV and receipt, then OPENBLAS_NUM_THREADS=1 python jtnm_probability_structure_20261213.py INPUT_DIR OUTPUT_DIR; python jtnm_probability_structure_audit_20261213.py INPUT_DIR OUTPUT_DIR. No new workflow, main, Part I, R3/R4 or manuscript changes. Next substantive gate remains authorized common-climate support and disjoint observer panels; true conditional dispersion and joint 27-state frequency response are not identified by these marginal slopes.
