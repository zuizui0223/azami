# Local TPD deletion audit while whole-region comparison runs (2026-12-10 JST)

Reopened actual /mnt/data/github-actions-artifact-16359742366.zip from successful run 48456835998. SHA256 6ab7656e31d359c54408ff906a29b174e8d4cb5831f8aa330ed0d3e62a0b4018 matches prior API digest; all eight member CRCs pass. Read local_native_introduced_comparison.csv, 448 rows. This is an arithmetic audit of existing output, not a refit or independent test. For each of the already reported central distance bands (100–900, 900–2000, 2000–5000 km), use the archived min/max TPD TV after deleting one local anchor within each range. Envelope for difference = introduced_min minus native_max to introduced_max minus native_min. This encloses combinations of separate single-anchor deletions, not confidence intervals, a common-support match, or a test against zero.

| Species/weight/support | 100–900 km | 900–2000 km | 2000–5000 km |
|---|---|---|---|
| CA record/all |[-.050117,-.018322]|[-.036737,-.016222]|[-.053904,-.028103]|
| CA observer/all |[-.055602,-.023507]|[-.037872,-.018829]|[-.075203,-.049793]|
| CA record/split-supported |[-.058732,-.007076]|[-.055454,-.017243]|[-.067447,-.013708]|
| CA observer/split-supported |[-.072662,-.020934]|[-.066036,-.028589]|[-.148262,-.043859]|
| CV record/all |[+.011070,+.039222]|[+.009556,+.030074]|[+.010333,+.027509]|
| CV observer/all |[+.003125,+.031039]|[+.002327,+.022784]|[-.010606,+.008260]|
| CV record/split-supported |[-.006632,+.028079]|[+.010458,+.040594]|[+.012311,+.049823]|
| CV observer/split-supported |[+.004113,+.035681]|[+.011911,+.038964]|[-.004845,+.040705]|

CA all 12 envelopes below zero; no single retained anchor deletion in either range reverses the descriptive difference. CV not a replication, mixed deletion envelopes. CA record/all annual W1 native/introduced .667565/.817385,1.037596/1.400431,1.673964/1.772359; ESS8.374522/9.360875,8.230130/8.851056,8.100587/8.878875; mean km635.658779/602.859249,1453.095787/1428.319773,3113.076720/3062.197445. Thus still different depths, observed climate and spatial supports. Does not resolve finite-sample upward TV bias, overall variance contraction, nonindependent endpoints, or only 5.41% maximin neighborhood coverage. Prior raw pair result remains: CA lower absolute semivariance largely reflects smaller overall variance, not a strong relative-distance effect. No change to causal/ancestry/convergence boundaries.

Run 48458909204 job148853993647: source-free tests and authenticated data restoration complete; empirical whole-TDWG3 regional pairs at full and equal observer depth still in progress, no artifact as of this check. No empirical results for this new comparison yet. Do not rerun or launch more analyses. Preserve all R3/R4 and previous nulls; no main/manuscript change.
