# Azami conditional repertoire reorganization — completed aggregate bounds (2026-12-10 JST)

Run [48523810217](https://github.com/zuizui0223/azami/actions/runs/48523810217), job 149073170059 SUCCESS. Fixed design cb200eb, implementation 84f5013, workflow 6b36277. Existing PR243 aggregate ZIP 16386221015 was downloaded in the runner and verified against SHA256 a1abe903f072fad54748e1b3ff971c64a83d937b6745fbe13f2887b872699ec3, all six member CRCs and the original COMPLETE receipt. Synthetic cancellation example and 100 finite 27-state joint-distribution lower-bound checks succeeded. All 123840 original draw rows, 215 comparison groups, two domains, two floors, six tails and full record/observer/four depth16 draws; output 15480 tail and 2580 joint consolidated group rows, 720 and 120 summaries. Exact component/residual/support mass and covariance identities checked. New aggregate artifact 16394160921, API reported SHA256 54575f16091bb54a9557bc5432299296c89d0666c8630c770badf7038065728f (1131694 bytes). The new output ZIP has not been independently reopened in this turn; results below are from actual successful job logs. No private source restoration, new statistical fits, sampling confidence intervals or causal claims.

## Whole-range low-chroma frequency (photographed-month3, represented density floor)

Values in percentage points (100 times recipient-climate probability-weighted conditional event probability difference). Positive and negative magnitude lower bounds apply simultaneously for any allowed completion of missing native climate probabilities; their sum bounds E_q|h_I-h_N|. Cancellation lower bound is 2*min(P_L,N_L), a lower bound on E_q|h_I-h_N|−|E_q(h_I-h_N)|. Direct net absolute lower bound is derived from the original full residual interval, not a point estimate of the true net. All are deterministic lower bounds for the estimated distributions, not counts of individuals, genetic ITV, or sampling CIs.

| Species / weight | Positive lower | Negative magnitude lower | Absolute conditional difference lower | Cancellation lower | Direct net absolute lower |
|---|---:|---:|---:|---:|---:|
| CA observer |0|0.642832|0.642832|0|0.642832|
| CA record |0|1.636315|1.636315|0|1.636315|
| CV observer |1.160081|0.914826|2.074907|1.829653|0|
| CV record |0.637428|1.053059|1.690487|1.274856|0.364489|
| CA depth16 |3.516428|14.596014|18.112442|0|18.112442|
| CV depth16 |2.159222|1.989928|4.149150|0|3.092626|

Depth16 rows average bounds over four draws; positive and negative means may come from different draws. Cancellation lower bound averages within-draw cancellations and remains zero for both whole-range depth16 panels; do not infer opposition from the two positive average components. The full-weight CV observer result is particularly informative: the aggregate frequency is compatible with native transport, but conditional discrepancy must be at least 2.0749 pp and at least 1.8297 pp of absolute conditional difference is hidden by cancellation. PR243 bounds allow unknown frequencies at unsupported climates but not uncertainty of the empirical native reference. No statistical rejection of a conserved biological response.

## Regional repeatability and native controls (photographed-month3, represented)

Count of regions where both opposing directional component contributions have nonzero lower bounds within at least one original draw. Whole-record/observer rows have one draw, depth16 rows four. Equal-region mean cancellation lower bound in pp.

| Species / comparison | n | Observer count / mean | Record count / mean | Depth16 any count / mean |
|---|---:|---:|---:|---:|
| CA introduced |50|8 / .1745|9 / .1345|15 / .1317|
| CA native leave-out |40|9 / .1307|8 / .0910|15 / .4573|
| CV introduced |74|30 / .6165|31 / .6047|17 / .1677|
| CV native leave-out |37|6 / .1760|7 / .1840|13 / .4169|

No depth16 group has opposing contributions in all four draws. CV has more frequent and larger bound on cancellation in full-weight introduced regional contrasts than ordinary native leave-out (not matched independent introductions), but this ordering is not retained with depth16. CV total regional low-chroma conditional discrepancy lower bound is NOT larger than native control under either full weight (observer 3.6940 vs 4.1083 pp; record 3.5813 vs 3.8269 pp). Emphasize opposing redistribution, not overall increased variation or greater actual conditional dissimilarity. Both estimates and bound tightness depend on support and sampling depth.

## Three-trait categorical conditional TV bound, represented floor

For each of the three photographed traits, fixed native q20/q80 categories, derive bounds on differences in conditional low/middle/high probability. Max across trait projections separately within shared and excess climate masses, then sum. This is a rigorous lower bound on the recipient-climate-weighted joint categorical conditional TV of the three-trait profile, not a fitted joint TV and not the JTNM soft-table metric. No sum across traits.

| Whole range | Annual3 observer / record | Photographed-month3 observer / record |
|---|---:|---:|
| CA |3.3933 / 2.6230%|3.9088 / 3.3910%|
| CV |3.6345 / 4.1308%|6.4717 / 6.3512%|

For photographed-month CV whole-range both full weights, the joint lower bound equals the chroma projection lower bound; angle and outline projection bounds are smaller (observer 1.1226% / 1.1407%; record .8167% / .5672%). This identifies the strongest guaranteed projection in this analysis, not the true contribution ranking or functional independence. Annual and photographed-month axes are different variable sets/scales, not a pure timescale intervention.

Regional equal-group joint lower bounds, photographed-month observer / record: CA introduced 8.3007/7.8088%, native 6.8870/6.0118%; CV introduced 9.4243/9.7106%, native 8.3374/7.4802%. Annual CV observer 8.3533% introduced versus 8.4834% native. Larger lower bound is not proof larger actual TV; depth16 bounds are much larger and native contrasts sometimes exceed introduced. All 6 endpoint and domain/floor/weight results preserved in artifact.

## Scope and stopping point

Adds a mathematically distinct result to R4: unchanged or similar aggregate phenotype composition can conceal opposite climate-conditional frequency discrepancies, and this can be quantified conservatively against a fixed contemporary native conditional reference without extrapolating unsupported climates. It is particularly clear for CV low-chroma full-weight photographed-month occupancy, but not a uniform two-species or depth-insensitive result. No independent ancestry, historical trait measurements, physiological niche, plasticity vs genetic adaptation, or measurement-error separation. Prior PR218/234/241/242/243 retained. PR246 JTNM is separately implementing direct nonlinear dependence and double-marginal balancing, so do not duplicate it. This aggregate diagnostic is complete; no more outcome-search regressions, external plant meta-analysis, R1–R4 replacements, manuscript or main edits.
