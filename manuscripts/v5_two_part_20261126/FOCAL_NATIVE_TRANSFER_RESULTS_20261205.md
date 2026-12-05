# Focal native-to-introduced climate transfer — completed, 2026-12-05

**Decision: neither focal species provides a validated predictive bridge from its own native climate associations to the observed introduced low-chroma deficit.** The descriptive directional agreement of the original macro association and introduced CV contrast remains, but cannot be treated as the focal species' own native relationship. This is the author-requested same-species test, not the separate nonfocal-taxa diagnostic.

## Execution and audit
Initial run 47482241458 restored inputs but failed on an incorrect module attribute; no estimates emitted. Fixed canonical chroma column import and added full synthetic analysis test in cb18bd1ac6c375773b77d983fbd79e60624a6c36.
[Run 47482710061](https://github.com/zuizui0223/azami/actions/runs/47482710061), job 145557144782, success. Artifact 15917326294, 8373 bytes, SHA256 `0dac303fba2e40c0ad8a3fa45f239cc67e5397ee38cf7bb3c1ab476f517461f6`. Downloaded ZIP hash and CRC verified. Independent aggregate audit: unique keys and expected 48 coefficient, 20 correlation, 12 native CV, 36 range profile and 24 pair-transfer rows; all 1999 coefficient bootstrap draws valid; interval nesting, observed-minus-predicted, reference-model skill and incremental MSE checks passed (max absolute arithmetic error 5.684342e-14). Frozen rounded low-tail contrasts reproduced independently from exported values; runner exact replay of original R4 passed. This audit is not an independent raw-record fit.

## 1. Native associations for each focal species
Same Part II native complete three-trait/observer-deduplicated cells: CA 1366 cells/24 regions; CV 1113/13. Fixed five CHELSA climate axes, separate species OLS, no introduced outcome used for training. Native low-tail definition is fixed original q20 joint-bin support; original Part I outcome is cell-median chroma, but its taxon-pair-centred estimator differs from these within-species spatial regressions.

| Species / endpoint | Native Pearson r with BIO15 | Standardized adjusted beta | Raw beta per 20 BIO15 units | Pointwise 95% interval | Bonferroni-four 98.75% interval |
|---|---:|---:|---:|---|---|
| CA / median C* | +.074565 | +.110207 | +.702679 | [.083466,1.330534] | [-.024957,1.571562] |
| CA / low-tail pp | -.021460 | -.053283 | -1.391873 | [-2.664883,.367261] | [-3.156515,.981276] |
| CV / median C* | -.076235 | -.057856 | -.825428 | [-1.760836,.733940] | [-2.002318,1.166164] |
| CV / low-tail pp | -.007352 | +.010561 | +.403624 | [-3.470199,2.523903] | [-5.017961,3.005735] |

Zero of four adjusted intervals exclude zero. CA median C* has a positive pointwise interval, but not simultaneous support. The CV point estimates do not reproduce the positive broad macro BIO15-chroma association (+.206/.226, original 1°/5°); no direct slope-difference inference was performed. As additional descriptive results, annual rain median C* coefficients per 500 mm are CA +.613496 [.098118,1.311714] and CV +1.181644 [.154446,1.862696], pointwise intervals only; not additional confirmed results.

## 2. Native geographic holdout
Leave-one-20°-region-out, original >=100 train/>=8 test cells and >=8 regions. CA 1344 cells/17 regions; CV 1106/11. Skill relative to training mean.
| Species / endpoint | Four climate cell/region equal skill | Five climate cell/region equal skill |
|---|---|---|
| CA median C* | -.013686 / -.010580 | -.003464 / +.009273 |
| CA low-tail | -.010582 / -.029413 | -.007231 / -.017832 |
| CV median C* | -.007534 / -.014283 | -.008706 / -.016113 |
| CV low-tail | -.001619 / -.000581 | -.004892 / -.004673 |

No endpoint clears both positive native skill gates. BIO15 helps both weights relative to the four-axis model for CA but not CV. Thus native predictive validation fails; downstream residuals are descriptive model inadequacy, not tests of altered reaction norms, selection or evolution.

## 3. Transfer without refitting
Original geographically matched introduced climate pairs (CA 30/9 regions; CV 146/14). All original pairs shown below; pair-weighted point estimates and pointwise independent native-/target-region bootstrap intervals.

| Species / endpoint | Observed delta | Predicted five-axis delta [95%] | BIO15 additive component [95%] | Observed minus predicted [95%] |
|---|---:|---|---|---|
| CA median C* | -.135891 | +.586499 [.017926,1.240668] | +.142644 [.005308,.362133] | -.722391 [-3.282105,2.220728] |
| CA low-tail pp | -7.090067 | -2.152165 [-4.079212,.014150] | -.282550 [-.705501,.069782] | -4.937901 [-23.293753,.657989] |
| CV median C* | +4.202670 | -.364376 [-1.172204,.729388] | -.433901 [-1.149805,.330193] | +4.567046 [.765131,6.735519] |
| CV low-tail pp | -9.389746 | +.053261 [-2.048377,1.327714] | +.212172 [-1.834137,1.548576] | -9.443007 [-13.592661,-2.833666] |

CA low-tail mean prediction has the observed direction but is much smaller, and only .283 pp is the BIO15 model component (not causal attribution). CV native association predicts nearly zero change in low-tail proportion and opposite sign of C* change. Do not interpret residual intervals as causal evidence because native prediction did not pass, climate extrapolation remains, and other sources of variation are unresolved.

| Species / endpoint | Five-axis transfer skill pair/region equal | Incremental MSE reduction from adding BIO15 pair/region equal |
|---|---|---|
| CA median C* | -.088002 / -.010273 | -4.550867 / -4.070889 |
| CA low-tail | +.038901 / +.061137 | +.951242 / +.025320 |
| CV median C* | -.016388 / +.037301 | -6.235314 / -3.214006 |
| CV low-tail | -.005167 / -.000143 | -4.608015 / -2.105585 |

Skill reference for transfer contrasts = zero difference, unlike native CV reference = training mean. CA low-tail shows small descriptive gain but not a validated bridge. CV adding BIO15 worsens both pair- and region-equal errors at both endpoints.

Operational native climate support (both endpoints within all marginal axis ranges and within heldout native 20-neighbor distance q95) retained CA 14/30 pairs in 8 regions and CV 71/146 in 7 regions; both fail the previously fixed >=25 pairs and >=8 regions joint gate. The supported-subset comparison is unestimated, not a zero effect. Full-pair transfer is extrapolative; observed-versus-predicted discrepancy cannot identify changed native-to-introduced relationships.

## 4. Manuscript implications
The climate context is still worth showing: CV novel climates have higher median BIO15 and lower low-tail frequency, consistent in direction with the aggregate macro finding. However, the same-species native test does not corroborate a transferable relationship. Do not state that seasonality explains the observed low-tail loss, that macro and within-species slopes are statistically different, or that introduced populations adapted genetically. Ecological fitting, standing phenotypic variation, source population composition, phenological/photographic sampling, unmeasured environments, and plasticity remain plausible and unresolved. Keep the original V14.3 results, older native-prediction failure and dry-season bridge null; retain this as a distinct diagnostic in SI. No more model/threshold search in this fixed comparison. No main, poster, manuscript binary, private-data, or release change.
