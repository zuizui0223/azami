# Fixed model–matched reporting comparison — 2026-12-09 JST

The matched run is complete (300 effects, all five design gates, original PR197 replay). The three marginal model jobs remain in progress. No new fitted result claimed.

The read-only script `v143_r2_compare_marginal_matched.py` checks all 600 model effects, 54 scores, 36 numerical certificates, 300 matched effects and native cutpoint equality. Compare the 150 common within-taxon equal-taxon rows by axis, trait and all nine deciles/mean. Compare signs, conditional intervals and envelopes, not effect magnitudes: model derivatives per SD and finite observed contrasts on different local support cannot be subtracted or normalized using the median exposure. Record and equal-pair weighting are not interchangeable; among-taxon results have no matched counterpart. Report all curves, q20 lower-tail = one minus exceedance, q80 upper-tail = exceedance, and mean. No favorable threshold selection or new significance. Predictive scores and actual matching exposure/overlap remain visible. Original PR197 90-degree event remains distinct. No new fit, main/Part II changes or inference of selection.

Use only after all artifacts are available and verified. This reporting utility is not yet empirically executed; its checks do not replace independent archive verification.
