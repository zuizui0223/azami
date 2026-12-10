# Binary source-photo composition: completed aggregate context (2026-12-10)
Checked actual PR218 readiness ZIP16379135871 (SHA256 743ddf4d7280e1643efcae1dbc702a97c217b671a385b6f9555af959c4c8bb9d) and PR243 ZIP16386221015 (SHA256 a1abe903f072fad54748e1b3ff971c64a83d937b6745fbe13f2887b872699ec3); CRCs pass. Computed exact algebra in the current local container and saved equivalent reproducible script audit_part2_binary_photo_composition.py at 7dec9087. This is an aggregate diagnostic for full pooled record-weight observations (all 161089), not PR247 equal-region North America/Europe or matched climate.
 
Full-cohort archive counts: CA native/introduced 45875/40577, photo links 77461/71974, one-photo observations 28495/23835, multiple-photo proportions .378855586/.412598270. CV 30560/44077, photo links 54803/80924, one-photo observations 17839/24718, multiple-photo proportions .416263089/.439208658. All four strata have nonmissing archived n_heads_observation, orientation_angle_degrees_n_usable_heads, and orientation_angle_degrees_median. These are counts of detections and archived eligibility, not actual stages or calibrated same-head measures.

## Exact bound
For each binary angle event, let q_a be the multiple-photo share, p_N the observed native event probability. Under a model in which only the one-/multiple-photo composition differs and the two conditional event probabilities are unchanged, (1-q_N)h_1+q_N h_2=p_N with both h in [0,1]. The sharp possible target interval is the image of that line segment under (1-q_I)h_1+q_I h_2. No fitted conditional rates or assumptions about their values. Bound is algebraic, not a statistical interval.
|Species|Endpoint|Native %|Introduced %|Sharp predicted %|
|---|---|---:|---:|---|
|CA|low angle|20.000|16.788|18.914–21.781|
|CA|middle angle|60.000|63.432|56.741–62.173|
|CA|high angle|20.000|19.780|18.914–21.781|
|CV|low angle|20.000|20.480|19.214–21.102|
|CV|middle angle|60.000|59.748|57.795–61.572|
|CV|high angle|20.000|19.772|19.214–21.102|

CA low-angle observed is 2.126 pp below the minimum, middle 1.260 pp above the maximum. All CV marginal values lie in their separate feasible ranges. The bounds are per-event necessary conditions, not proof of common joint composition in CV; the middle is a complement. CA's coarse one-/multiple-photo count composition alone cannot exactly account for observed full-range angle frequencies *if conditional event frequencies are unchanged*. Finer count distribution, differential detector behavior, usable-head count, stage and viewing angle may still explain differences; this does not establish biological change. No model fit or inferential sampling test.

The distinct empirical metadata standardization (fixed design df36945c, implementation 7791c4e5, run48571235770) tests joint photo/usable-head/month and single-head subsets on the fixed PR234 regional roster. Synthetic balance/support gates passed; empirical outcomes still pending at this checkpoint. Preserve all prior results, original R1–R4, main, and manuscript unchanged.