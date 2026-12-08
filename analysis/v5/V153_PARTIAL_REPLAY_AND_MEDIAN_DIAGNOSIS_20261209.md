# V15.3 partial validated result and weighted-median crossing diagnosis

Run 48136757071 authenticated the exact original source and observer metadata, then passed replay of all 15 original 1-degree R2 coefficients and bootstrap intervals, and all 46 V14.6 fixed-label/pair points. The 1-degree rows in job 147727247828 are validated provisional partial results. The 5-degree point median replay stopped with 3 of 8 values mismatching (max absolute difference .00253314); no final aggregate artifact was published.

| Original 1-degree reference, fixed legacy eligibility | Rain-angle | BIO15-chroma |
|---|---|---|
| Original cell, original taxon bootstrap | .117065 [.015444,.220213] | .205943 [.066978,.347645] |
| Gaussian kernel, original taxon bootstrap | .053215 [-.031208,.136262] | .203445 [.052643,.342204] |
| Original cell, source observer/geographic/taxon refits | .117065 [-.057769,.217615] | .205943 [.058013,.356758] |
| Gaussian kernel, source observer/geographic/taxon refits | .053215 [-.107432,.201395] | .203445 [.041768,.356724] |

Kernel minus cell rain-angle paired conditional change -.063850 [-.189371,.060870]. Auxiliary mixed representation point slopes: cell climate/kernel phenotype .053378; kernel climate/cell phenotype .082970. Both are diagnostic only; neither paired change excludes zero under source refits. Within-taxon joint R1 positive for both cell and kernel under source refits; among-taxon intervals include zero. The loss of rain-angle nominal support occurs with either change separately in this reference frame; not proof that the association is absent.

Diagnosis: the optimized weighted median used a separately reduced weight sum and an early near-half tolerance for both types of aggregation, whereas the historical V14.6 kernel uses the total from sorted cumulative weights and a strict first crossing before its tie check. At a near-exact half-weight crossing this can change the selected observations. Repair the cumulative order and threshold to match the original kernel, retain robust equal-cell tie convention, add source-free near-half tests, retain strict empirical replay gates. This is a numerical correction, not a new estimator search. Repaired run must regenerate both references; do not treat these partial results as final until checked. No further change to bandwidth, sampling target, climate, trait, pair selection or inference plan.