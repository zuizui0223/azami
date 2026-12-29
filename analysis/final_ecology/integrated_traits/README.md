# R2 endpoint-specific replay

[Run 52445641696](https://github.com/zuizui0223/azami/actions/runs/52445641696) used code bf1db6aa27640b3fc534ee1eb002da8a2510d95a. This is a post hoc sensitivity motivated by prior results. It is not an independent test or a uniform sample.

The workflow restores authenticated S1 data, legacy geometry and frozen GrabCut measurements. It uses the v43 historical eligibility cohort for orientation (153527 observations) and restricts chroma and outline to the intersection with usable GrabCut measurements after the original gates (145233). Membership still depends on legacy eligibility. No new observations are admitted. It is not a general all-available-record method.

The driver assigns sources before fitting. All slopes come from observation-level inputs with the historical 1 degree, 24 draw estimator and section, taxon and spatial covariance. Archived estimates are checked only for validation. The 15 primary slopes form one Holm family. The Actions artifact also includes controls.csv with panel-specific corrections and coverage.json. Files here preserve the integrated estimates and diagnostics from the run log.

All nine covariance fits converged. Boundary counts in the integrated fits were zero for orientation, one for chroma and three for outline. Interpret variance estimates cautiously. All three focal pointwise intervals excluded zero. Only seasonality and chroma survived Holm15. Under identical common support the rainfall-angle interval includes zero (p=0.06165). Report the paired comparison alongside this analysis.

To repeat, run .github/workflows/r2-integrated-traits.yml on this branch using the same repository secrets and upstream encrypted artifacts while available. The workflow triggers on changes to its own file or the driver on this branch. Manual dispatch requires the workflow on the default branch. No raw data are committed.