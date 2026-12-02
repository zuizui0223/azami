V14.3 — aggregate evidence candidate
===================================
AUTHOR REVIEW ONLY. Not an approved deposit or submission package.

Purpose
-------
These tables preserve already reported aggregate estimates and full selected
coefficient families for the two-part, four-result manuscript. They permit
independent checks of reported values, multiple-testing arithmetic and fitted
curve formulae. They do NOT permit independent refitting from observations,
reconstruction of geographic matching, image measurement, or resampling of the
original records. No third-party data redistribution rights are inferred.

Contents
--------
Result 1: Four two-grain resemblance tables (five-axis and matched three-axis
specifications). excess = reduction in standardized distance beyond permutation
expectation; p and holm are raw and two-grain Holm-adjusted probabilities.

Result 2: All signed coefficients for five and three climate axes and
collinearity diagnostics. The four focal coefficients are identified by
sample=all_cells, scale=within_pair, annual_rain/angle or
precipitation_seasonality/chroma. This is a main-text biological result with
exploratory pointwise intervals, not a multiplicity-adjusted confirmation,
independent replication between grains or experimental response.

Result 3: Occupied climatic density outside a reference core (coverage=0.95),
raw five-dimensional climate-volume ratios, and three-dimensional trait
hypervolume intervals. The fraction shared with the contemporary native
reference is not Jaccard overlap; raw volume is not background-corrected mass.
q0125 and q9875 are the 97.5% interval bounds. The majority-sharing threshold
is 0.5; the climate-volume ratio criterion is 1.

Result 4: Four direct marginal endpoints and both sets of conditional curve
tables. The adopted cross-range uncertainty is the regional endpoint-deletion
jackknife. The historical-versus-adopted table preserves the superseded
covariance inference for audit; use holm12, not holm12_original, and use the
jackknife, not original, curve intervals. Novelty coefficients include both
native_core95 and density_surplus. Conditional curves are normalized relative
to native-median values and are not fitness curves or selection gradients.
The marginal width is q90 minus q10; low-chroma frequencies are proportions,
not counts. These two comparisons are different estimands.

The observation-year table is a metadata audit, not authentication of historical
capture dates. Cohorts overlap and must not be added. The package does not
include the complete supporting-information or figure-source inventory.

How to check
------------
Extract the ZIP and run Python 3.10 or newer:
    python verify.py

No additional packages, network or credentials are needed for these aggregate
checks. The manifest stores SHA-256 hashes and byte lengths. Verification checks
all table sizes, the four result families' reported statistics, Holm arithmetic,
1,414 fitted curve values and the cohort/date summary. It does not rerun the
original permutation, bootstrap, matching or fitted models from private inputs.

Access boundary
---------------
Original observations, photos, precise locations, individual/processed input
matrices, encryption keys and author-only manuscript files are not included.
Original analysis/replay code and author-side source provenance are managed
separately. There is no final public DOI, anonymous reviewer link or new licence
grant. Neutral filenames and removal of direct author links do not guarantee
double-anonymous review, since public evidence may be recognizable. The authors
must approve rights, access route, and the final submission materials before
distribution. Do not use this candidate alone to claim full reproducibility.
