# Part II: source-conditioned and joint-association context before observer replication

## Independently reopened completed artifacts (2026-12-10)
Actual local ZIPs: PR246 16391973265 SHA256 ae5525166c3ffd2b64200ba7ba9014a644d5f1ad3cfbdc1b598a215e07597b86; PR245 16387164168 SHA256 2d62813143d73e7cba393134593ea991f3ba90768899b677fab57bca747a42b7; PR243 16386221015 SHA256 a1abe903f072fad54748e1b3ff971c64a83d937b6745fbe13f2887b872699ec3. All three hashes match pinned records; all 14 archive members CRC pass. PR245 result interpretation from its verified result record at 980b963f, not a new independent source-prior recalculation. PR246 actual metrics.csv read locally: 5160 rows,37 columns, joint-climate-conditional JS identity max 5.274e-16. Recomputed all TDWG3 group means, depth16 mean over four original draws, then native/introduced equal-region means. A group is flagged if any of its original draws IPF status != balanced. Retain all groups for primary means. Post hoc nonflagged-only results below are descriptive support sensitivity; not a revised primary roster or matched comparison.

|Species|Weight|Domain|h|Native mean balanced TV|Introduced mean balanced TV|Intro−native|Flagged native/intro|Nonflagged native/intro|Nonflagged intro−native|
|---|---|---|---:|---:|---:|---:|---|---|---:|
|CA|record|annual3|.6|.082245|.082115|-.000130|16/39|24/11|+.009308|
|CA|observer|annual3|.6|.096724|.090227|-.006497|15/38|25/12|+.014342|
|CA|depth16|annual3|.6|.324996|.316038|-.008958|39/50|1/0|NA|
|CA|record|annual3|1.2|.020257|.017296|-.002961|3/0|37/50|-.001022|
|CA|observer|annual3|1.2|.022554|.017872|-.004681|3/0|37/50|-.002952|
|CA|depth16|annual3|1.2|.098296|.097523|-.000773|4/8|36/42|-.000230|
|CA|record|flowering3|.6|.135304|.145778|+.010474|2/8|38/42|+.008843|
|CA|observer|flowering3|.6|.152413|.154755|+.002341|2/9|38/41|-.005222|
|CA|depth16|flowering3|.6|.396721|.381872|-.014849|36/50|4/0|NA|
|CA|record|flowering3|1.2|.029471|.030323|+.000852|0/0|40/50|+.000852|
|CA|observer|flowering3|1.2|.032600|.031180|-.001420|0/0|40/50|-.001420|
|CA|depth16|flowering3|1.2|.116925|.107224|-.009701|1/0|39/50|-.009977|
|CV|record|annual3|.6|.096308|.081903|-.014405|9/51|28/23|-.022496|
|CV|observer|annual3|.6|.109448|.089270|-.020178|11/51|26/23|-.029584|
|CV|depth16|annual3|.6|.353174|.333842|-.019332|37/74|0/0|NA|
|CV|record|annual3|1.2|.023776|.018193|-.005582|0/8|37/66|-.006285|
|CV|observer|annual3|1.2|.024693|.018059|-.006634|0/8|37/66|-.007647|
|CV|depth16|annual3|1.2|.106086|.102785|-.003301|1/15|36/59|-.003413|
|CV|record|flowering3|.6|.144074|.185287|+.041214|1/16|36/58|+.028957|
|CV|observer|flowering3|.6|.161281|.197652|+.036371|1/20|36/54|+.012882|
|CV|depth16|flowering3|.6|.406809|.430138|+.023329|35/74|2/0|NA|
|CV|record|flowering3|1.2|.034874|.043002|+.008128|0/0|37/74|+.008128|
|CV|observer|flowering3|1.2|.038185|.044710|+.006525|0/0|37/74|+.006525|
|CV|depth16|flowering3|1.2|.120371|.120881|+.000510|0/0|37/74|+.000510|

All 12 annual whole-roster differences negative, but CA full-weight h=.6 nonflagged-only differences positive on much smaller and unmatched rosters. All six CV photographed-month differences positive, but h=.6 depth16 all74 introduced regions flagged; h=1.2 depth16 difference near zero. Thus retain the full-roster descriptive result while not claiming robust effect size or elimination of annual association. CV h=.6 nonflagged observer/record estimates attenuated to .012882/.028957. Conditional trait JS difference is not the same as double-marginal balanced association TV: at primary h=.6, CV photographed-month observer intro−native conditional trait JS is -.006420 bits (record -.001833). Neither metric identifies causal changes or sample-bias-free effects. Finite representations and marginal balancing weights matter; no new P values.

PR245 historically constrained CA North America comparison, 13 source scenarios and 46 target regions, monthly climate: low-angle deficit 13/13 and all single-region omissions, low-chroma deficit 11/13 and 10/13 after all single-region omissions (western-only compatible), middle angle derived complement 12/13. Annual representation weaker. Important source-sensitivity result, not a global source assignment or real gravity-angle/stabilizing-selection evidence.

## Next fixed reproducibility check
PR248 design bb47b795 corrected the arithmetic inventory before any outcomes (41,280 rather than 20,640 original full-weight rows). Implementation 11094dcf, workflow bad2a3d5, run48525692291. Same 161089 observations, 215 groups, original full-data climate mass design, two globally observer-disjoint halves, six fixed endpoints, four functionals and both floors/domains/weights. Bounds include unavailable climate mass for both arms. This asks whether PR243's within-climate conditional residual repeats across observers; shared design, thresholds, native references, and regional dependence prevent independent population inference. Not an IPF rescue or repeat search for favorable endpoints. At check setup/checkout/Python succeeded and dependency installation ongoing, empirical output not available. No original estimator, manuscript, figure, main or Part I edit.
