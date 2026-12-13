# CV regional specificity — independent aggregate audit (2026-12-13)

Continuation of PR309's completed 12-job fixed historical/spatiotemporal transfer analysis, not a new model fit. Reopened all twelve actual aggregate archives from run 49057545408, matched all published SHA256 digests, verified all 120 ZIP member CRCs and declared row counts. Independently replayed all five model contrast identities (Brier and absolute frequency gap) for 55,920 endpoint rows: 559,200 checks, max error 2.56739e-16. All 65,240 score rows and 11,710 category rows preserved. The existing verified report provides additional support/coverage and six-tail audits. No raw refit.

## 1. Fixed component-level native donor N001, all-date CV introduced targets
Signed frequency residual = observed high20_chroma minus native donor RF frequency on each specific bilateral target set, not an actual native-versus-introduced prevalence contrast. Before prior correction:
| Component | geographic context | depth32 record / observer (pp) | depth64 record / observer (pp) | bilateral n32/n64 |
|---|---|---:|---:|---:|
| I001 | North America | +4.566/+4.566 | +8.561/+8.678 | 403/338 |
| I002 | Australia | -4.278/-4.519 | -5.713/-5.941 | 336/262 |
| I003 | principally South Africa | +.923/+1.282 | -.856/-.985 | 183/110 |
| I004 | Ecuador/Colombia | +3.088/+3.088 | unsupported | 66/26 (latter not scored) |

The depth32 and depth64 draws have different sampled targets and donor libraries; not independent replications. At depth64 I001 and I002 show opposite signs even after donor-prior recalibration; at depth32 Australia prior-adjusted residual is slightly positive (+.718/+.470 pp). Do not claim an invariant adjusted frequency direction. I005/I006 and unresolved labels lack scored comparisons. Positive Brier advantage of local RF over prior-adjusted native RF for I001 at depth32 but not clearly depth64; I002 record both depths positive pointwise intervals, observer depth64 crosses zero. I003/I004 too few 5-degree blocks for intervals. Frequency residual ranges are specification ranges, not confidence intervals.

## 2. Is crossing the range boundary worse than ordinary geographic transfer?
Nested TDWG3, all-date, observer weight, high20_chroma. Use original matched-category contrasts on identical targets within each depth. Positive = prior-corrected cross-range error minus within-range other-region same-period error. Join target labels across depths; actual targets/donors can differ. Equal label means:
| labels | n | depth32 | depth64 | positive both | negative both | opposite signs |
|---|---:|---:|---:|---:|---:|---:|
| all | 14 | .00091147 | .00014790 | 4 | 5 | 5 |
| I001 North America | 11 | .00152118 | .00099354 | 4 | 2 | 5 |
| outside I001 | 3 | -.00132413 | -.00295275 | 0 | 3 | 0 |

Outside North America the three common labels are NSW, VIC and CPP; none has an interval at both depths. Only BRC has intervals at both depths overall, both span zero. This is a descriptive geographic influence diagnostic, not an independent test or an estimate of an invasion effect. In recent panel the non-North-American two common labels change mean sign across depths (-.003072 to +.004242). All adverse cases retained. No robust replicated evidence of cross-range excess beyond ordinary geographic turnover, even though earlier pooled PR303 range specificity remains valid on its own support.

## 3. Scientific boundary and action
Do not generalize high-chroma enrichment to all introductions or to novel climates specifically. North America dominates the original pooled CV support. Geographic history, donor composition and local ecology remain competing explanations; published first-record dates are national documentary context, not residence time or source lineage. PR309 historical anchor sensitivity has no adequate replicated cross-range contrast. Keep R3/R4 conclusion on measured trait repertoire sharing and partial seasonal low-tail reconstruction, with geographically heterogeneous high-tail departures. Do not initiate further predictor search or claim selection, genetic adaptation, or replicated independent introductions. Part I/main/manuscript unchanged.

Reproducible local audit: azami_history_regional_audit.py SHA256 a0c9ce232aac5a55c603632efa9d4314c9a706710ad00292735c0abed767264b; component CSV 0ca3a57e50538f280322d6092beabf505dbf94a70258e6c261525b75d7be13d7; matched-depth regional CSV feae028afade66d0fc9bdf62ed080b3db6a6f61fb56110a9a76213c7cf01745f. Files supplied in chat.
