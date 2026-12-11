# V18 exact precipitation component decomposition — verified result (2026-12-11)

Run 48698176679, job 149690680790 SUCCESS. Actual aggregate ZIP 16480700667 SHA256 2456f4d86dab5714694f85d66781937c01880fc69730e576457b10ae94c25b42; all seven CRCs passed locally. 138 component/equality rows, 12 M3 replay rows, 90 historical replay rows, 6 old direct contrasts, 3 diagnostics, 3 within-support rows. Independently joined the actual PR264 ZIP (SHA256 bd4fa75b27797b005750f06346016c6b63e2ac6447d980d09b5dee7d660eb8f2): maximum absolute M3 replay error across beta/p/limits 2.465e-14 and historical replay error across beta/p/limits/Holm 5.693e-13. All source and synthetic gates passed.

## Primary finding: cross-level precipitation moderation of chroma

242 taxa, 186436 chroma observations, 152 original modeled blocks. With both squared terms also decomposed and all original linear covariates retained:
| Component | beta | block-score 95% | block-score Holm12 | delete-block 95% | delete-block Holm12 |
|---|---:|---|---:|---|---:|
| centered within P × within S | +.000197 | [-.086218,.086612] | 1 | [-.108661,.109055] | 1 |
| mean P × within S | -.105048 | [-.160410,-.049687] | .003027 | [-.174757,-.035340] | .040642 |
| mean S × within P | +.044031 | [-.029311,.117373] | 1 | [-.052600,.140662] | 1 |

Only the chroma mean-rain × within-seasonality component passes Holm12 by both original methods. Chroma equality test (three product coefficients) Holm .040155 score and .356084 deletion: method-sensitive, not definitive evidence that all component effects differ or that cancellation caused the earlier null. All angle and outline primary terms unsupported after correction. Original M3 among-minus-within contrast for chroma -.068902, score interval [-.174422,.036618], deletion [-.191009,.053205]; no direct level difference supported. The 3-component result is a new, distinct estimand and does not convert the old regional or M3 interaction into a significant effect.

The conditional fixed-effect within-species seasonality slope at the taxon climate centroid is .020144 -.105048*mP + 2*.012139*mS (mP, mS in original V18 standardized units). With mS=0 and other fixed covariates held constant, example mP=-1,0,+1 gives .125192,.020144,-.084904. These are illustrative algebraic evaluations, not supported estimates for particular taxa or proven reversal in the occupied climate space. Two-unit slope contrast at fixed mS is -.210096; intervals [-.320820,-.099374] score and [-.349514,-.070680] deletion, simply a rescaling of the primary coefficient. No independent P value.

For chroma, 133/242 taxa occupy all four strict within-taxon sign quadrants (81 with >=5 records each); their records are 185548/186436 and 183834/186436 respectively. This is a support diagnostic, not a claim of balanced coverage or observer independence. Annual precipitation is a sampled climate-niche mean, not a measurement of drought stress or physiological sensitivity. Image chroma is not pigment concentration. Cross-sectional associations, fixed archived covariance, conditional modeled-section/taxon uncertainty and geography confounding remain. No changes to main, adopted R1/R2, manuscript or Part II.

A robustness check of the one supported component against other mean-climate moderators and geography is scientifically distinct from another search for significance. Keep the previous negative results and do not adopt the component finding as confirmed until checked.
