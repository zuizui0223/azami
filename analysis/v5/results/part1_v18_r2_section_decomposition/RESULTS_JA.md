# V18 R2 — section-decomposition results, 2026-12-09 JST

## Execution and verification

[Run 48217212874](https://github.com/zuizui0223/azami/actions/runs/48217212874), job 148008507075, source commit `6410754b9cbcfc9372f2597c56b94cfa910ea4f7`: all steps successful, authenticated original source restored, 45 V18 coefficients and Holm-adjusted block-score P values reproduced to their displayed precision, original 8/45 block-score and 5/45 delete-modeled-block support counts reproduced. Both mapped fits and all ten deletion fits per trait completed. First run 48217148414 failed at output-directory creation (FileExistsError); fixed by creating the parent only, not changing the model. Aggregate artifact 16244420898, 17,281 bytes; API SHA-256 e23dbcb056cc4f91552a553cad6661724612a7cabbf7d139760b14286ef0f098. The ZIP bytes have NOT been independently hashed here. The three CSVs alongside this report are the 240 coefficient, 3 support, and 6 diagnostic rows extracted from the successful job log at its displayed precision. All 240 coefficient keys unique; both Holm30 families independently recalculated from logged P values, max discrepancies 6.000e-11 and 9.000e-14. This is a log-derived aggregate verification, not an independent fit.

## Matched support and estimand

The same 100 mapped taxa in ten scheme-prefixed historical sections (seven multi-taxon, three singleton), with angle/chroma/outline observation counts 163322/179206/169143, enter both mapped specifications. 142 unmapped taxa remain in the unchanged global V18 model. Original z units, Vecchia15 graphs, covariance ratios/ranges and random intercept/within-taxon slope structures unchanged. The new specification decomposes sampled taxon climate means into equal-taxon section means and deviations from them; this estimates conditional slopes, not causal mediation. A change from global242 to mapped100 reflects composition as well as model support; the matched mapped-original to mapped-decomposed contrast is the relevant diagnostic.

## Focal point estimates

| Trait / climate | V18 global among | Mapped original among | Decomposed within taxon | Decomposed within section among taxa | Decomposed among sections (descriptive) |
|---|---:|---:|---:|---:|---:|
| angle / annual precipitation | +.120427 | +.114004 | +.005998 | +.014171 | +.125857 |
| chroma / annual precipitation | -.138257 | -.193411 | +.024892 | -.250775 | +.060042 |
| chroma / radiation | -.322962 | -.305162 | -.020120 | -.366950 | +.009539 |

Rain–angle: same-support within-section slope is attenuated (from .114004 to .014171). The between-section point is positive, but its delete-section interval [-.358738,.610451] is wide. Direct between-section minus within-section contrast .111686 has block-score interval [-.050581,.273953] and delete-section interval [-.316194,.539565]. Do not say section differences fully explain or causally generate the original association. Both the within-section slope and its contrast with within-taxon slope are Holm30 unsupported.

Rain–chroma: negative association remains on the same support, stronger point after decomposition, but within-section Holm30 .247958 and 1 for block score and delete-section respectively. Direction remains negative in all ten deletions, not a supported slope in the planned multiplicity family.

Radiation–chroma: within-section slope -.366950, block-score 95% [-.421466,-.312434], Holm30 2.97074e-6; delete-section 95% [-.450913,-.282986], Holm30 .000118049. The within-section minus within-taxon slope -.346829 is also supported (block-score Holm30 8.76623e-5; delete-section .000765834). The ten leave-one-section slope estimates range from -.377645 to -.335273. The between-section slope is near zero but imprecise; no statistically established difference between section-level and within-section slopes. Thus the mapped-sample negative species-level radiation association persists even after explicit section-mean decomposition; it is not solely a consequence of contrasts between the mapped sections under this model.

## Complete planned inference

Block-score 5/30 supported: radiation–chroma within-section slope and hierarchy contrast, annual mean temperature–angle within-section slope -.066063 (Holm .00527305) and hierarchy contrast -.109501 (.0357743), mean temperature–outline within-section slope +.051191 (.0375330). Only the two radiation–chroma terms also pass delete-section Holm30 (2/30). Other three positives are exploratory, not robust by the second uncertainty method. All planned terms, nulls, and descriptive between-section estimates are retained. Between-section P values were not calculated, and the ten-section uncertainty is approximate, not calibrated for few clusters. The old V17 shared-geography audit remains relevant; historical section labels are not a phylogeny, and section centering does not remove all geographic or phylogenetic confounding.

## Decision

Keep global V18 R2 frozen and retain this matched-support analysis as a supplemental hierarchy diagnostic. The strongest evidence is the radiation–chroma among-taxon association within mapped sections and its difference from within-taxon slope. Rain–angle attenuation motivates section-structured interpretation, not definitive causal attribution. No new model selection, geography terms, threshold search, or refit needed. Main, R1, and Part II unchanged. The full artifact remains the precision source.
