# Climate-blind spatial phenotype atlas — verified result (2026-12-10)
PR222. Original run 48454252354, execution 3b398678baaf0514c8b2382f2fe343cef4dcd4e6; both species jobs SUCCESS. Actual downloaded archive hashes recomputed and match API, all 14 CRCs pass:
- CA 16358428594 sha256 059f89d3b60108a63d420cb587bb8ce97280bf417490278e9eff26e1c29402b2
- CV 16358572672 sha256 8f83a294a4466fc284f4441b1aeb271043b0bfb7974012ff2afbf85360d244ad
Local verification: 18 coverage rows, 24 validation rows, 60 field summary rows, 6 reference rows, 4 PNGs (2091x1542 frequency and 2091x1100 mean/variation). Source counts 45875/40577 and 30560/44077; receipts, coverage conservation, marginal probability sums/ranges, quantile order, holdout support and gain identities verified (max gain discrepancy 5.35e-16). Map inspection finds shared frequency colorbar overlaps third column of both original images; mean/variation maps legible. Plot-layout-only fix abe2c4f2 reserves explicit margin, separate colorbar axis and overlap assertion. Original numerical result preserved; do not call updated rendering verified until replay.

## Whole-domain descriptive spatial atlas
Fixed 900-km geographic kernel, 5-degree supported display tiles; equal cell/observer weights and average of globally disjoint observer halves; no climate predictors. Values are equal averages of supported tile estimates, not whole-range observation-weighted proportions or inferential native–introduced differences.
| Species | Range | Tiles | Records in displayed tiles / total |
|---|---|---:|---:|
| CA | native |74|44931/45875|
| CA | introduced |49|40085/40577|
| CV | native |60|29835/30560|
| CV | introduced |71|43036/44077|

| Species | Metric | Native | Introduced | Change |
|---|---|---:|---:|---:|
| CA | low chroma |.193486|.172372|-.021114|
| CA | high chroma |.189511|.212259|+.022748|
| CA | middle angle |.593980|.658802|+.064822|
| CA | high outline |.195552|.170953|-.024599|
| CA | local covariance trace |2.757288|2.408749|ratio .873594|
| CA | joint category TV to full native |.136602|.147990|+.011387|
| CA | observer-half TV |.246503|.211387|-.035116|
| CV | low chroma |.182262|.150195|-.032067|
| CV | high chroma |.195690|.237257|+.041568|
| CV | middle angle |.610043|.593559|-.016484|
| CV | high outline |.216284|.196702|-.019582|
| CV | local covariance trace |2.863638|2.843244|ratio .992878|
| CV | joint category TV to full native |.130644|.170001|+.039358|
| CV | observer-half TV |.210658|.267463|+.056805|

CA trace contraction and CV near-maintenance consistent descriptively with distinct earlier PR218 variance estimands; not a new independent replication or tested species contrast. TV between observer halves exceeds respective mean TV to native reference in each scope; different comparators, not a calibrated uncertainty bound. No mechanism claim.

## Validation (fixed broad TDWG1/range baseline minus field loss, positive favors field)
All 24 gains negative; 21 of 24 conditional pointwise upper bounds below zero. Marginal Brier gains:
|Species/range|other observer half (tiles/blocks)|block+observer holdout (tiles/blocks)|
|---|---|---|
|CA native|-.004936 [-.009060,-.001753] (74/15)|-.013904 [-.024927,-.006634] (65/10)|
|CA introduced|-.002264 [-.005643,.000727] (49/10)|-.006684 [-.010718,-.003526] (41/8)|
|CV native|-.001163 [-.002202,-.000173] (60/11)|-.015303 [-.025861,-.007477] (55/10)|
|CV introduced|-.004088 [-.006081,-.002459] (71/19)|-.009735 [-.016654,-.004321] (61/15)|
Joint Brier and mean MSE also never improve. Do not promote fine-scale geographic field as predictively validated. This is a fixed-scale kernel diagnostic, not proof of absence of spatial structuring or biological variance. Sparse or mismatched support, observation noise and estimation variance remain. No tuning to salvage positive results. For next ecological step distinguish broad geographic frequencies and local predictive information; use observer/space-holdout validation before interpreting environmental overlays. Preserve all PR218–221 adverse results, original R3/R4 and main/manuscript. No restricted source rows exported.
