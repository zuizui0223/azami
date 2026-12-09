# R1 full-covariance delete-block refit — verified 2026-12-09 JST

Run [48268080676](https://github.com/zuizui0223/azami/actions/runs/48268080676), job 148179081807, source 57cab195284da577d62e18f819c2f957d421e3e9. All steps succeeded. First run 48268010448 failed after the original four correlations replayed, at NameError spatial_kernel (missing A. namespace); corrected code call only. No altered statistical specification.

Downloaded actual aggregate 16265218673, 16,477 bytes; independently verified SHA256 224262f5fb29b29f9725c209ba042b16f59c2dd50b905a2874f8f2d81a3130bb, ZIP CRC, three members. All 366 deletion keys unique and valid. Maximum projected gradient .000382756, maximum two-start objective gap 2.84479e-7. Independently recomputed all 24 fixed/refitted interval limits from deletion coefficients; max discrepancy 3.33e-16. All six original full slopes and fixed-variance intervals replayed by the runner. No new source sampling uncertainty covered by this check.

| Panel | Endpoint | Standardized slope | Re-estimated covariance delete-block 95% sensitivity interval |
|---|---|---:|---:|
| Global 242 | HDR | .0300267 | [.0140877,.0459657] |
| Global 242 | density overlap | .0371838 | [.0197463,.0546213] |
| NA 41 | HDR | .0475380 | [-.1308967,.2259727] |
| NA 41 | density overlap | .0618690 | [-.1301502,.2538882] |
| Japan 12 | HDR | .0498599 | [-.4526881,.5524079] |
| Japan 12 | density overlap | .0591280 | [-.5180130,.6362690] |

Global 152/152 deletions for each metric; one boundary per endpoint. NA 22/22 each and Japan 9/9 each; all 62 regional deletions have a boundary component. Total 64 boundary rows. Boundary fits pass numerical gates but do not establish reliable distinct variance components. Only the global model has positive intervals for both metrics; no global molecular tree, regional molecular-adjusted evidence inconclusive. Same small standardized association under alternative covariance uncertainty treatment. This is a conditional deletion sensitivity, not calibrated confidence or a new P-value family. Keep V14.3 regional, V18 original, PR199 and all V19 nulls. Do not call this independent evolutionary convergence or adaptation. No main/R2–4/manuscript changes.

The next single targeted audit is geographically clustered observation support: deleting existing spatial holdout folds and reconstructing observed climate/trait KDEs, on retained-taxon support, compared to full observations restricted to the same taxa. This changes observational support rather than covariance specification. No new threshold/scale tuning or significance selection.
