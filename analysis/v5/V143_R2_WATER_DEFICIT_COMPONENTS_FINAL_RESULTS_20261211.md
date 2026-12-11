# V14.3 R2 annual/seasonal deficit components — completed final water-deficit audit (2026-12-11)

## Verified empirical completion

Run [48710520173](https://github.com/zuizui0223/azami/actions/runs/48710520173), job149732367524 SUCCESS. Actual ZIP16486271618, SHA256 020e77b6bf0db9a76ed781fd20cb37ce67fac006ea28365394c286b6f165c3c6, all nine CRCs passed. Receipt V143_R2_WATER_DEFICIT_COMPONENTS_COMPLETE. Independent aggregate auditor executed on actual PR268 and PR269 archives: 84 old seven-column coefficient/interval rows, 180 new/old point intervals/P values, 36 component contrasts, 72 paired main-coefficient differences, all covariance blocks and Holm3 passed. All 24 climate-source receipts and coverage.csv identical to PR268; 1999 identifiable resamples in every mode. Both original-cell and complete-case variants retained all original regional/taxon keys and 24 graphs. Maximum absolute beta difference between variants 7.831e-6; max component-contrast difference 6.565e-6. No imputation or covariance refit. All intervals conditional on original fixed regional Matérn/Vecchia covariance; component slopes use a common original D3 scale (127.99 mm / 102.28 mm at 1°/5°), not independently standardized component SDs.

## Primary chroma contrasts

| Grain | Component | Beta | Conditional 95% | Nominal p | Crossed 95% | Holm3 (primary only) |
|---|---|---:|---|---:|---|---:|
| 1° | Annual baseline | -.089688 | [-.446076,.266699] | .621840 | [-.647803,.405797] | .621840 |
| 1° | Seasonal deviation | .164712 | [-.004228,.333651] | .056016 | [-.034059,.421892] | .168048 |
| 1° | Annual minus seasonal | -.254400 | [-.696691,.187890] | .259595 | [-1.044341,.377327] | .519191 |
| 5° | Annual baseline | -.229250 | [-.586865,.128365] | .208957 | [-.628882,.141628] | NA |
| 5° | Seasonal deviation | .028157 | [-.186037,.242350] | .796681 | [-.232930,.310973] | NA |
| 5° | Annual minus seasonal | -.257406 | [-.740187,.225374] | .296021 | [-.895705,.316836] | NA |

No primary contrast survives Holm3 or the crossed family intervals. The signs are descriptively opposite, but neither a genuine difference between components nor cancellation of established effects is demonstrated. Seasonal deviation is the difference between original regional D3 median and annual-baseline median, not an observed individual drought event. 1° and 5° are sensitivities, not independent replication.

## Does separating deficit components explain BIO15?

| Model | 1° BIO15-chroma beta | 5° beta |
|---|---:|---:|
| Adopted five predictors | .205943 | .226287 |
| Six incl. P x S | .188864 | .203925 |
| Seven incl. D3 | .190344 | .200295 |
| Eight incl. annual/seasonal components | .207584 | .219668 |

Eight-column BIO15 conditional intervals [.084788,.330379]/[.054853,.384484], crossed [.039561,.339429]/[.028815,.353821]. Paired 7→8 coefficient change +.017239 [crossed -.031168,.061181] and +.019374 [-.024836,.068179]. No detectable attenuation by separating deficit components. Historical Holm30 non-support remains. No claim of a multiplicity-controlled novel effect.

P x S–chroma at 1° becomes nominally nonzero in the eight-column model (-.109246, conditional [-.212218,-.006274], p=.037583), but crossed [-.198592,.013659] includes zero; at 5° -.079340 [-.207940,.049260], p=.226587, crossed [-.200485,.137085]. This isolated pointwise support in a post hoc sensitivity does NOT overturn the prior interaction nonconfirmation.

Using actual joint covariance and previously archived rainfall quantiles from PR263, conditional BIO15 slopes at low/median/high rainfall (20/50/80th percentiles) under M5:
| Grain | Low | Median | High |
|---|---|---|---|
|1°|.295955 [.130310,.461601]|.263531 [.110279,.416783]|.187338 [.027129,.347548]|
|5°|.281130 [.047596,.514663]|.254424 [.041242,.467605]|.195915 [-.018464,.410294]|

Intervals here are model-based simultaneous bands across rainfall levels via the two-coefficient confidence ellipse, not across all tested models or spatial-resampling bands. Broad positive regional association at 1°, not dry-only specificity.

## Secondary endpoints and decision

Seasonal component–angle at 1° -.181399 (nominal p=.045944) but crossed [-.421855,.027753]; 5° -.167703 (p=.228091). The previously observed seven-column negative D3–angle relation no longer survives crossed resampling when split. 5° seasonal component–outline +.376895 (p=.023144) but crossed [-.064576,.747038]; all remaining component point intervals include zero. No new robust shape mechanism.

**Disposition:** retain original adopted additive V14.3 R2 on main; archive PR263–269 as supplementary tests, no new water-deficit/window/predictor search to rescue significance. The most stable descriptive colour result is BIO15–chroma, not lower precipitation or measured drought. The hypothesized dry-side moderation and water-deficit mechanism are not robustly supported. No causal mediation, adaptive selection, plant water status or anthocyanin concentration claim. The result does not rule out actual drought physiology or other timing/soil mechanisms; historical climate normals and photo timing are proxies. No edits to main, Word manuscript, R1 or Part II.

## Suggested manuscript sensitivity text (English)

The positive regional association of photographic chroma with precipitation seasonality persisted after including a precipitation-by-seasonality interaction and a three-month climatic water-deficit proxy. Separating deficit into its annual mean and observation-window deviation did not attenuate the seasonality coefficient, and neither deficit component nor their direct contrast was robustly supported. Although the fitted seasonality slope was steeper under lower annual precipitation, the interaction was sensitive to the uncertainty method. These results do not establish drought stress as the mechanism linking precipitation seasonality to floral chroma. All comparisons were conditional on the original regional support and fitted spatial covariance; they are post hoc sensitivity analyses, not independent confirmations.
