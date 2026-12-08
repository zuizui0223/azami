# Grid-free hierarchical multiscale climate model — verified result (2026-12-08 JST)

[Run 47955846183](https://github.com/zuizui0223/azami/actions/runs/47955846183), job 147105480931, source commit 70ee6bf3f5954d9f5755a94250f8cbc13fcd5b9c, completed successfully. Four synthetic tests, authenticated original S1 and all three maximal trait cohorts. Artifact 16121911651, 60835 bytes, independently downloaded ZIP SHA256 cddc34456a35ba63ecfb6dd4b9277f2018c701b2fa09c15711d4820fa66af504 matches API digest, CRC passed. Inspected all 585 signed rows, all 27 valid fit/replay/sensitivity combinations, all delete-block solves valid; independently recomputed Holm45 and Holm75 from full-precision CSV (maximum discrepancy <5e-15). No cells or minimum taxon cutoff, all original eligible records, fixed joint z-scale, original five within-taxon random slopes shared across broad/local components; known historical sections have random effects, unmapped taxa retained.

## Baseline model robustness
Fixed-covariance replay reproduced all coefficients within 4.9e-11. Replacing conditional score sandwich with fixed-covariance delete-modeled-block jackknife: 6/45 Holm-supported (original score sandwich 8/45). Angle–annual rain among taxa +.120807 [.068478,.173137], Holm .000446; among-minus-within +.106761 [.052019,.161504], Holm .007023. Chroma–radiation among -.322822 [-.436764,-.208879], Holm 4.42e-6; among-minus-within -.308141 [-.421626,-.194655], Holm 1.30e-5. Chroma–annual rain among-minus-within -.180343 [-.268232,-.092455], Holm .003359; mean-temperature among-minus-within +.174676 [.069814,.279539], Holm .049601. Chroma–annual rain among coefficient itself no longer Holm-supported (.1151); outline temperature-seasonality within coefficient no longer Holm-supported in baseline. These are robustness checks using the same data, not independent replication.

## Multiscale primary h1000, Holm75 (8/75)
|Trait|Climate axis|Estimand|Beta|Pointwise 95% interval|Holm P|
|---|---|---|---:|---|---:|
|chroma|radiation|among taxa|-.322864|[-.436203,-.209524]|.00000636|
|outline|radiation|local within|-.036290|[-.049066,-.023514]|.00000683|
|angle|temperature seasonality|broad within|+.232087|[.135664,.328511]|.00033162|
|angle|annual rain|among taxa|+.120802|[.068489,.173115]|.00074341|
|angle|temperature seasonality|broad minus local|+.260787|[.144649,.376925]|.00123626|
|angle|temperature seasonality|among minus broad|-.234979|[-.347753,-.122205]|.00439121|
|outline|temperature seasonality|local within|+.040409|[.019295,.061523]|.01544315|
|outline|precipitation seasonality|broad minus local|-.190331|[-.291921,-.088740]|.02034515|

## Temperature seasonality and angle: fixed sensitivity, not new tests
|Specification|Broad|Local|Broad minus local|Pointwise interval of contrast|
|---|---:|---:|---:|---|
|h500 fixed|.113368|-.043208|.156576|[.012984,.300167]|
|h1000 refit|.232087|-.028700|.260787|[.144649,.376925]|
|h2000 fixed|.445111|-.012261|.457372|[.013861,.900883]|
|h1000 nonspatial fixed|.240073|-.030990|.271063|[.135906,.406220]|
|h1000 m30 fixed|.230044|-.026881|.256925|[.143291,.370559]|
|h1000 alternate order fixed|.228806|-.028121|.256927|[.143193,.370661]|

At h2000 the broad coefficient alone has interval [-.018162,.908384]; the contrast pointwise interval remains positive. Broad climate variance fraction (equal taxon, ratio Var(B)/Var(W), nonorthogonal components) .35220/.16389/.03028 at h500/1000/2000. Beta times empirical SD of B is .01688/.02357/.01943 angle z units. Thus larger raw broad slope at large h does NOT mean stronger typical effect; typical marginal scale of association is modest. Do not infer optimal spatial scale or true causal effect. The broad/local decomposition is sampled-support continuous climate smoothing, not a biological population partition. Broad-minus-local is a slope contrast in fixed shared climate units.

Rain–angle broad within +.207958 [-.236104,.652019], local -.000073 [-.050557,.050411], difference +.208031 [-.271843,.687905], not Holm-supported; broad rain variance fraction .04757 (angle equal taxa). Retain strong among-taxon positive association, do not claim general within-species rainfall sorting. Chroma among-radiation persists, neither broad nor local rain/radiation/precipitation-seasonality coefficients supported. Outline local radiation and temperature seasonality directions remain in all fixed sensitivities; precipitation seasonality contrast spans zero at h2000. Outline is orientation/rotation-sensitive photographic proxy and primary residual covariance range hits lower bound 5 km whereas baseline ~5000 km upper bound; keep outline secondary. Angle/chroma primary refits two starts agree to .00069/.00213 objective units, scale 8.02/7.01 km. All 27 fits valid; primary outline has two variance/range boundaries. Uncertainty conditional on covariance/preprocessing; known sections or unmapped taxa blocks, not phylogenetic or cross-taxon spatial adjustment. No verified measurement of true posture, pigment, causal adaptation or independent data replication. Baseline and multiscale results are different estimands, not substitutions.

Predictive validation run 47956562397 ongoing at this checkpoint. Pooling script and source-free tests workflow run 47957085935 completed success; do not treat individual successful folds as complete CV. Main, Part II and manuscripts unchanged.
