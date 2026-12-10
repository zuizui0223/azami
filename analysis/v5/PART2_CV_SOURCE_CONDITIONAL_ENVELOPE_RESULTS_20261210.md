# CV source-conditional envelope — verified completion (2026-12-10)

Run48526868323 SUCCESS, actual downloaded ZIP16398131292 SHA256 18dcd601de00b89c5aaf62f79ecf797297e86bda5c6960b75065cb1647fd4a1f, all four members CRC pass in active container. Receipt COMPLETE, 30560 native/44077 introduced observations,37 native/74 introduced regions,127872 regional rows,2304 summary rows,1152 calibrated rows. Recomputed all summary means (maximum discrepancy 3.33e-16), residual identities <=3.33e-16, calibrated bounds <=4.45e-16; unique regional keys. Three nested outer envelopes obey containment (zero violations). Original PR234/243 replay error in receipt <=2.34e-15. Aggregate audit, not independent raw-data refit.

Photographed-month climate, represented density floor, low-chroma covariance, native-calibrated bounds:
| Source scenario | Observer | Record | Observer represented full mass (introduced equal-region mean) |
|---|---|---|---:|
| pooled native |[-.011816,-.005198]|[-.012658,-.006463]|.979384|
| Europe equal-region |[-.010797,-.004979]|[-.011925,-.005993]|.981993|
| temperate Asia equal-region |[-.011294,-.005414]|[-.011879,-.006788]|.989253|
| unrestricted regional outer |[-.234648,+.203585]|[-.230159,+.189729]|.238494|
| positive-mixture outer |[-.234613,+.203581]|[-.230065,+.189675]|.238640|
| represented-only outer |[-.151022,+.138417]|[-.140913,+.121792]|.997793|

All three outer envelopes include zero in every one of their 192 calibrated comparisons across both weights/domains/floors, all six events and four functionals. At regional level the unrestricted/positive/represented-only envelopes exclude zero in 17/24/38 of 21312 rows respectively, not zero in every region; these rows are not independent tests. Pooled/Europe/Asia fixed references show negative covariance and positive shared-mass, negative excess-mass residuals for low chroma in both full weights; full-frequency calibrated bounds include zero for pooled/Europe, negative for Asia. Annual covariance remains unresolved even for three pooled references. Primary unrestricted envelope has zero all-donor represented target mass under annual climate, ~24% under photographed-month climate, so very weak identification. Even represented-only sensitivity is broad because donor conditional values vary. None of these envelopes is a fitted coherent mixture, actual ancestry, statistical confidence interval, or evidence that a particular source history can reproduce all observations.

PR248 actual ZIP16396021353 hash 6508b774f63582150b6e962fbf5ecc8899fa0b7e66250ba67e1dcddf0b6764ea and 7 CRCs checked again. Recomputed CV low-chroma covariance both-half/both-weight negative upper bounds: 40/74 introduced,5/37 native; residual identities <=2.23e-16. Split-by-weight calibrated signs partial (3/4); geographic omission robustness not universal. PR247 CA angular contraction compatible with arbitrary contemporary source mixtures in pooled two-moment envelope. Retain these negative and partial results.

Scientific disposition: fixed pooled/continental references do not reproduce CV full-weight photographed-month low-tail localization, but freely varying source conditional profiles are too poorly constrained to distinguish source history from post-arrival change. This closes the particular source-envelope test without claiming causal selection or tuning donor fractions. Do not treat source compatibility as a proof of historical origin. JTNM availability-referenced niche breadth (PR246) is a distinct descriptive ecological question, not conditioned on identifying founders. No main, manuscript, original estimators, new raw fit or significance tests.
