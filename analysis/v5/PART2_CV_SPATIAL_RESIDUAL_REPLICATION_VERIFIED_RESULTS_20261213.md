# CV spatial residual replication — verified result and disposition (2026-12-13 JST)

## Provenance
PR312 run 49067459137, job150933026047 SUCCESS, executed workflow head8c0d596a2f6e74c4864824671e8a3b7a250c4dba. Actual archive16657212858 SHA256 f0d018a100a3380e3b1d1c728139f1a64dc9e62e038977704b6e5bac01f4f702, all9 member CRCs checked. Original source161089, exact environmental sources and component gates;128 PR307 joint-replay rows (14464 numeric checks, max6.661e-16), D1/PR273 replay passed. All864 training rows descriptive; 648 empirical comparisons:432 descriptive repeated-geography,192 matched-only,24 no matched support; 3240 distance rows. Executed local aggregate audit:9432 checks max3.6993e-16. Both aggregate audit and fixed local-shrinkage diagnostic reruns byte-identical (all derived files). No individual raw refit or spatial coordinates exported. Actual empirical outputs distinguished from previous toy simulation.

## Primary CV chroma, adjusted, soil/habitat3x3, 5 degree
12 descriptive settings (two backgrounds x two weights x three panel pairs). Matched common mass26.019–32.961%, repeated-context common mass8.213–16.554%, 4–21 repeated block-context cells in2–8 distinct geographic blocks. High-chroma centered cross-panel covariance positive4/12, correlation range -.786760 to+.802277. All four same-period late0 vs late1 contrasts have negative high covariance and negative multiclass half-blend local gain. Positive directions switch between earlier-to-later observer split and weighting; background variants share underlying records. Fixed .5 local vs context correction multiclass Brier gain -0.005728 to+.002179, positive2/12. Fixed .1 and .25 blend positive4/12 each. Total covariance positive4/12; remaining8 no positive common blend can improve this realized matched evaluation by the exact quadratic identity. No claim of a population null or independent p-value. Same-test oracle remains descriptive only.

## Full context and resolution sensitivities
CV chroma, adjusted, 12 settings per resolution:
| Context / degrees | baseline tilt gain positive | repeated geography | high covariance positive | local .1 gain positive | local .5 gain positive |
|---|---:|---:|---:|---:|---:|
| biome/BIO4, 2 |12|12|9|9|0|
| biome/BIO4, 5 |12|12|10|10|2|
| biome/BIO4, 10 |12|12|10|8|3|
| soil/habitat, 2 |4|12|4|3|0|
| soil/habitat, 5 |4|12|4|4|2|
| soil/habitat, 10 |2|12|9|8|7|
| full PC3, 2 |8/8 matched|0|NA|NA|NA|
| full PC3, 5 |7/12 matched|0|NA|NA|NA|
| full PC3, 10 |7/12 matched|0|NA|NA|NA|

Coarse baseline tilt uses training-only early native/introduced observer buckets and heldout geographic folds, with fixed prior features/weights. Adjusted coarse chroma 36/36 positive Brier gain .001973–.016105; raw22/36, -.005613 to+.012712. Adjusted soil/habitat baseline tilt 10/36 positive; raw14/36. Coarse local .1 gains adjusted27/36, half-blend5/36, so some residual repeatability on coarse contexts is supported descriptively, not wholly absent. Soil/habitat 10-degree adjusted local half-blend7/12, but raw0/12; repeated support2.842–16.189%,3–9 blocks. No stable scale choice. All three traits retained: adjusted coarse baseline gains angle34/36, outline7/36; soil/habitat angle1/36, outline14/36. Adjusted soil/habitat angle local .1 positive29/36 and .5 positive18/36; do not generalize chroma null to all trait outcomes. Full PC3 no repeated geography in all216 outcome/specification rows (192 matched-only,24 unmatched). Absence of a spatial estimate is not evidence for no structure.

## Distance limitation
Primary five-degree adjusted chroma, same-block high centered cross-product positive4/12; other blocks <500km positive10/12, 500–1000km8/10 supported, 1000–2000km3/4 supported, >=2000km0 supported. Weighted total over distance bins zero by construction. These differences do not identify monotonic distance decay; same-block cross-product weighting differs from covariance, and support varies by distance. No fitted spatial range or permutation p-value.

## Scientific disposition
Spatially and observer-disjoint broad reweighting is reproducible for adjusted coarse climate contexts, but not universally robust to added conditioning and raw weights. No stable fine-context chroma local correction at primary resolution; weaker correction rescues only a subset. Strongly limited repeated geographic support, especially full PC3. Do not conclude lack of regional genetic structure, isolation by distance, climate independence, selection or genuine population history. Existing broad temporal repertoire result and regional differences remain valid on their own support; spatial correction is not a new positive general mechanism. Finish this prespecified diagnostic without threshold rescue or selecting a best scale. Main/Part I/manuscript unchanged.

Local files: azami_spatial_verified_16657212858/verified_scores.csv; azami_spatial_shrinkage_16657212858/local_shrinkage_scores.csv; all54 resolution-context-outcome summary rows in azami_spatial_disposition_summary.csv SHA256 89dd29f02ba0a19b7ceb7f231179e3a73e1a4a4793963a7ee3a4251555ec9347. All local output files supplied in chat. Original aggregate archive pinned above.