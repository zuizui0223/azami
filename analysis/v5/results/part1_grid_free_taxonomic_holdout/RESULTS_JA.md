# Grid-free taxonomic-block prediction — verified complete five-fold result (2026-12-08 JST)

[Run 47956562397](https://github.com/zuizui0223/azami/actions/runs/47956562397), commit 0a08de6cd621a4ceab060a69f3a75ad83e495fe7. All five jobs 147107903140, 147107903003, 147107902895, 147107902548, 147107903035 succeeded. Five ZIPs independently downloaded, SHA256 and CRC checked. Artifact IDs and SHA256:
- fold0 16122376502 / 48188c00b09ebc76cb1063433aa3cdbf1bad8b6ca7f444c51a70b93cfd834ba0
- fold1 16120709702 / caf89a22dba77d7844fd6d134cbd0a4fe0c2109aec61b042f243bd543ca267dc
- fold2 16120589003 / 4ecda91ea537adcfca445c9b6243b9b12dce08ce918ec83a119aaee795c8950e
- fold3 16122246917 / 93bc762e3b10de5ccce3dfee89378b7ca7e45de3243fb98d36790131c6391568
- fold4 16121831137 / 6b4f779aa49f4849ca3cc684731d2e10177d5509c46c810675ca579fb5908be2

Independent aggregation of ZIP CSVs: identical source/map receipts, 15 coverage rows, 30 estimated/converged diagnostics, 360 unique scores; max MSE arithmetic discrepancy 8.89e-16. Summed holdout taxa/records/within-taxon pair-supported taxa = angle 244/170066/207, chroma 244/186439/209, outline 243/176048/209. 100 mapped taxa and 10 section blocks represented exactly once per trait. No missing folds. Source-free tests of pooling workflow 47957085935 succeeded. Independent local aggregation preserves literal model label "null" (pandas default NA parsing of that label initially caused a local assertion failure, corrected by reading with keep_default_na=False; no model rerun or altered score). No claim that the separate completed-run audit workflow was dispatched.

## Pooled prediction errors (actual held-out denominator, all 5 folds)
Positive percentage = reduction relative to the reference. Taxon mean is equal-taxon weighted, centered within-taxon error averages within each eligible taxon then weights taxa equally; raw record prediction weights observations. Reduced fixed predictor sets use the full model's training-only covariance, not separately optimized covariance models. Existing global common standardization and held-out sampled taxon climate means are available covariate/reference information, not an external prospective dataset.

|Trait|Spec|Mean: among-only vs null % (positive folds)|Mean: both vs within-only %|Within: both vs among-only % (positive folds)|Records: both vs null % (positive folds)|
|---|---|---:|---:|---:|---:|
|angle|nonspatial|3.1174 (4)|3.1174|0.0297 (3)|-0.5182 (3)|
|angle|vecchia15|3.1181 (4)|3.1173|0.0315 (3)|-0.5424 (3)|
|chroma|nonspatial|13.7390 (5)|13.7390|-0.0681 (2)|-10.8113 (3)|
|chroma|vecchia15|13.5095 (5)|13.5038|-0.0604 (1)|-10.7428 (3)|
|outline|nonspatial|-2.6048 (0)|-2.6048|0.0356 (3)|-0.4286 (1)|
|outline|vecchia15|-2.3486 (0)|-2.3488|0.0337 (3)|-0.4597 (1)|

Vecchia15 mean MSE model/reference: angle .2597531/.2681130; chroma .3648907/.4218853; outline .1934427/.1890038. Centered within-taxon MSE: angle .8794274/.8797041; chroma .6966866/.6962661; outline .9375611/.9378771. Record MSE: angle 1.1319041/1.1257974; chroma 1.6816827/1.5185481; outline 1.2005712/1.1950771.

## Biological interpretation and limits
Mean climatic niches improve held-out taxon-average chroma prediction on every fold, modestly angle on 4/5 folds, not outline. This is evidence for predictive structure of the full five-climate predictor set in sampled taxon means, NOT validation of the individual radiation or rainfall coefficient. Centered within-taxon predictions improve negligibly or worsen. Observation-weighted errors worsen for all traits; cannot claim general accurate prediction of individual photographic phenotypes. Fold sample counts highly unequal (chroma test records 2392–93699, taxa 48–49); retain all pooled results and fold directions. Multiple local optimum gaps/boundary fits remain (angle spatial start gaps up to 189.05; outline up to 46.20), numerical robustness is not global-optimum certification. Section holdout is not independent phylogenetic or geographic transfer, no random effects estimated from held-out responses. No new significance tests. All results conditional on the historical taxonomic mapping, photo measurement, sample selection and observed sampled climate means. No main/Part II/manuscript modifications.
