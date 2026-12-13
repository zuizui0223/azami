# CA/CV module specificity — verified matched-specification temporal transfer (2026-12-13 JST)

## Provenance and verification
Run49074129563 SUCCESS, head418991abb980e06348655f5ec7064f30b76096de. Actual CA archive16659967475 SHA256 32a1e1ca43b3c9f729953233cacda4d959dac80f869d0ccaff7cb61872e27f39, all10 ZIP CRCs passed. Original S2 161089 and exact D1/PR273/PR307/CA geographic component gates. 128 support rows, 992 model rows; 112 supported conditions/832 model rows, 16 insufficient full-PC3 conditions/160 model rows retained. 64044 state rows and3360 coefficient rows. Independent aggregate audit reconstructed exact Dirichlet smoothing, bounded coefficients, projected gradient, all prediction probabilities, scores, marginal projections and raw-zero mass:686820 numeric checks, max6.66134e-16, max projected gradient3.46827e-7. PR307 replay14464 checks max6.66134e-16. Byte-identical rerun of all four CA output files. Raw KL infinite all112 supported cases; finite models compared against fixed smoothed native reference.

Original CV artifact16658463410 SHA256 38b4efcf88ba638faefdfe68f7cb7c560c38ba7fbde2363e6eeb1614dc74c135 rechecked; existing independently verified CV models CSV SHA256 949dc77bd25231ba69e459c1ee2cece4d590fa3f0f1d2384f83080f4a4ee4621 matches prior verified report. Matched 112 specification labels, not identical cell environments or same individuals. Both species native reference and thresholds differ. No raw refit or external biological replication.

## Primary adjusted, three non-PC3 contexts
Single-module models vs same smoothed reference, aggregate 48 supported specification labels per species:
| Metric / module | CA improves | CV improves |
|---|---:|---:|
| KL / chroma |21/48|46/48|
| KL / angle |38/48|31/48|
| KL / outline |28/48|21/48|
| Brier / chroma |29/48|38/48|
| Brier / angle |35/48|31/48|
| Brier / outline |32/48|30/48|

Coarse biome/BIO4 adjusted 16 labels: CA mean KL baseline .04449775; chroma .04499582, angle .04304500, outline .04454056. CV baseline .08387450; chroma .06685939, angle .08398852, outline .08373442. Angle has lower KL than chroma in 12/16 CA, chroma lower than angle16/16 CV. CA angle Brier improves12/16; CV chroma16/16. CA angle mean KL gain .00145275 (~3.26% of its mean baseline), CV chroma .01701510 (~20.29%). These percentages are ratios of mean losses, not explained variance, comparable biological effect sizes, or formal interaction tests. The two species' baseline losses and distributions differ.

In adjusted soil/habitat3x3 CA angle improves KL12/16 (mean +.001140), CV chroma14/16 (+.019065). 9x9 CA angle14/16 (+.002466), CV chroma16/16 (+.019498). CA all112 supported raw+adjusted: angle KL86/112, chroma55/112, outline70/112; angle Brier79/112, chroma70/112, outline74/112. Thus angle is useful in CA but small and not uniformly successful; outline does not show the same robust conditional transfer. Full PC3 common mass CA adjusted .706–1.169% (2–3 cells, 12/16 supported); raw .182–.537% (1–3 cells,4/16 supported). All other contexts retain 16 per adjustment. No full-scale causal contrast.

## Pair association terms and interpretation
CA pair vs main KL improves28/112 and Brier34/112. Mean KL worsens in every adjusted context, with severe losses on sparse full PC3; the only positive average raw context is soil/habitat3x3 (+.000075). CV pair vs main KL0/128 (0/112 matched). This does not imply species-specific biological interaction or epistasis. CA sex and developmental stage remain plausible confounders; existing source table is observation-level medians not guaranteed common-head measurements. PR311 provenance actual artifact16658449998 passed CRCs, has no photo/head IDs in the original measurement table, 25699 observations with one archived photo and one usable count for each trait. This proxy does not identify common head, sex or stage. PR315 separate fixed sensitivity started, no empirical result yet. No new image requests or phenotype labels. Main/Part I/manuscript unchanged.

Local reproducibility: azami_ca_joint_temporal_audit.py SHA256 705513f6276a2f86d525e25bd3e16826116127ec1a10eba4d9a8daf910346b73; CA verified_models.csv SHA256 971b58c058c4660706f6bcaa8583bd7f2c40fccaf1f6edec13f48651ffd22d64; species_module_comparison.csv 865b597a583beae3f70a5400052d595f509b44c0a028ca525c480cb0f4bf690c; species_single_module_comparison.csv d2aeb265af07fba2be7351e56b31fca154101c9cfabd723186f09b359d933e40. Files supplied in chat.