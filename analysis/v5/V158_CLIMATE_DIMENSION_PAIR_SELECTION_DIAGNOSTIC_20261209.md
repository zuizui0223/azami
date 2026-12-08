# V15.8 — diagnostic of climate dimension and taxon-pair selection on exact V15.7 support

Author asks why 3 vs 5 climate axes change the findings. These are the original V14.3 historical definitions, not new variables: annual precipitation, mean annual temperature, radiation, plus temperature and precipitation seasonality. The original per-axis RMS threshold is kept (.9 at 3, .9*sqrt(5/3) at 5). No source, anchors, bandwidth, cohort, measurement or numerical scaling changed.

Executed on the same 80 eligible taxa/153496 same-head observations, original V15.7 fixed legacy masks, 24 rarefactions, 499 identical taxon multinomial bootstrap draws. Exact replay of all 24 published R2 coefficients AND both bounds across 3/5 axes passed to 1e-10. Cross predictor width with the original 3-axis eligible pair set, 5-axis eligible pair set, and intersection, always using ALL valid Cartesian location dyads and the original signed within-pair-centered moment estimator. All 72 coefficient rows retained; 6 configurations, 3/5 predictors x 3 traits on each pair set. No candidate primary model selected by sign or P.

## Selection counts (mean per draw)
| Eligible pair support | Count |
|---|---:|
| Three axes | 279.500 |
| Five axes | 128.208 |
| Both | 112.458 |
| Three only | 167.042 |
| Five only | 15.750 |

Analogue location pairs (within eligible taxon pairs) 3032.542 vs 1048.042; within shared eligible taxon pairs, 1539.292 vs 962.542, overlap 748.750, lost 790.542, gained 213.792. Adding two axes under RMS normalization does NOT give nested masks or pair sets. Repeated draw counts not independent sample sizes.

## Rain-angle crossed diagnostic
| Pair set | Three predictors | Five predictors |
|---|---|---|
| Three-axis eligible | .076899 [-.020096,.181974] | .047808 [-.059422,.152359] |
| Five-axis eligible | .034826 [-.052755,.140001] | .011948 [-.078413,.107001] |
| Intersection | .035200 [-.048977,.139861] | .012551 [-.077827,.107080] |

Paired total change -.064951 [-.115724,-.002290]. Average of the two paths through the 2x2 crossed diagnostic: predictor-set component -.025984 [-.066262,.001576], pair-set component -.038966 [-.073613,.017769]. Sum equals total in every replicate. Point allocation ~40/60%, descriptive only; neither individual component interval excludes zero, not causal attribution. Shared-pair addition -.022650 [-.064800,.007355]. Rainfall VIF 1.015–1.227, no evidence of severe rainfall collinearity in these designs.

## R1 among-taxon support dependence
Observed all-minus-analogue joint trait distance (not permutation-centered excess): full three-axis .032965, full five-axis -.003742. Shared eligible taxon-pair set with three-axis labels .000665 and five-axis labels -.000783. The substantial positive observed contrast at three axes is not retained on the common pair set. This demonstrates strong sensitivity to composition of eligible comparisons, not evidence of causal climate mechanisms or significant differentiation. No new permutation P values or spatially calibrated inference.

## Method implication
R1 climate analogue membership legitimately depends on environmental definition. Preserve the original five-axis question and the three-axis sensitivity, report both directions. R2's signed differences need not mechanically inherit the R1 climate-analogue eligibility; an independently justified common-support estimator can separate the predictor-set question from pair-selection effects. That would change the R2 target and needs a named matched-support bridge, not an automatic replacement or significance-directed selection. All V14.3–V15.7 results preserved. No change to Part II or manuscript.

Executed aggregate-only archive azami_v158_climate_dimension_diagnostic.zip, 7347 bytes, SHA256 e701fd11915edc51f05b16071fc668a4e6622bca8d4350120ccd823825be2e5c. Contains diagnostic script, coefficient table, paired changes, support and R1 observed contrast, receipt. Requires exact prior private prepared input and V15.7 dependencies; no source records or identifying matrices included.
