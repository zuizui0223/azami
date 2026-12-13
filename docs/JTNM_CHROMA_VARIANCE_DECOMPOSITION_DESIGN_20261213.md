# Part II: chroma variance decomposition on the frozen JTNM support

## Question
In CV, does residual chroma broadening within measured climate bins arise from changing representation of existing low/middle/high chroma classes, or shifts in their conditional first/second moments? CA is the fixed comparison species. This is a descriptive statistical mechanism test, not a genotype, reaction norm, fitness or selection test.

## Fixed cohort and estimands
Use the exact original S2 161089 roster, global direct runner c471101984e1fccae7e1726fa5393d0483c0ef7f, original native scaling, chroma thresholds, original5/PC3 representations, coarse/quintile bins, backgrounds, weights, and observer split. Replay all 192 global cases / 480 summaries against actual archive 16661388440 SHA256 bf8be97e227493040eedbefc13345b5fc5976fd87a2d7c1aa1fa8ff2b6a10346; preserve every legacy output field, cohort, support and source gate. No new predictor, threshold search, raw export or alteration to main/manuscript. Regional direct 96 rows are a separate future extension, not included in this run.

For each previously eligible climate bin, with state probabilities p and conditional means mu and variances v, compute W(p,v)=sum(p*v) and B(p,mu)=sum(p*(mu-sum(p*mu))^2). W+B is original chroma variance within that bin. Average by the identical original shared climate weights. Report exact full-support W/B and state masses. No invented moments for absent states.

For the counterfactual, require all three states represented in both arms, with strict >=5 positive-weight records and >=3 distinct observers per state in each arm; positive-only (>=1 each) sensitivity fixed before execution. These are analyst-chosen descriptive support rules, not tests of significance. Use the same state gate for full and both observer halves on four-way climate support. Report retained climate mass and count, explicit no-state-support failures; no threshold rescue or extrapolation.

On each common state support, change p and (mu,v) in both orders and average the two paths. For W, separately attribute frequency and conditional variance; for B, separately attribute frequency and conditional mean. Frequency total plus conditional moment total exactly equals variance change, including negative offset terms. These are symmetric statistical decomposition terms, not causal shares. Report signed terms and same-support delta, no ratios where delta near zero. All aggregate output integrated; no bin identifiers, per-bin tables, observations, photo or user identifiers.

## Gates and interpretation
100 randomized synthetic examples cover frequency-only, moment-only, absent states, and common four-way gate. Old JTNM full replay checked before upload; exact within-bin variance identity checked per summary. Retain original source/hash/benchmark verification, original authorized job permission scope and cleanup. No new data acquisition.
The three classes are intervals of measured continuous chroma, not established morphs or genetic categories. Fine climate bins still contain environmental heterogeneity; staging, observation and photographic variation may contribute. Interpret observer halves as sensitivity, not independent populations or significance. Do not equate pooled frequency attribution with selection.
