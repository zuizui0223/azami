# Part II 科学的採用記録 — 全球スケール、R3/R4の区別、時間階層（2026-12-10 JST）

著者の指示「まず原稿よりパート2確定」に従った解析側の採用記録。原稿、図、main、既存の固定推定量を変更しない。主解析と追加検証の区別を固定する。著者による最終的な採否は別途必要。

## 1. 実データ監査

今回の再集計は、PR234 run48494767367の実ZIP16377071557（SHA256 02615e39ee78e2e775d924c4cf0e9a2370cae81139a21614944c73bd2bb866a2）とPR235の実ZIP16376248714（b1000af28cfce811be539e3c121d89b39a0fe71b393d4d3a658b322735c0a9b5）、16377143283（d2e819a93d8c43c7a4f6c8ac221df2ba35c5a0e98682430fe126b7d2081ed475）をローカルでSHA256照合、全20メンバーCRC確認。PR234の7839地域指標行と78集計行、PR235の各384 heldout score行を読み直した。新しい生データfit・画像検証・P値探索は行わない。

## 2. R3：環境分化と観察表現型分化の非対称性

全161089観察（CA native45875/introduced40577, CV30560/44077）。在来・移入域の3次元平滑化密度重複（record）：CA 年気候.248017、撮影月周辺気候.504267、表現型.954772；CV .380468/.496316/.937607。固定深度対応地域の名簿（CA40在来/50移入、CV37/74、計201種×地域×range units）では、同じ16撮影者/arm、四固定drawの比較で、移入地域の対在来参照非類似度−在来leave-out地域の対残余在来参照非類似度が、CA annual+.137239, monthly+.164898, trait−.007209、CV+.143681,+.186557,+.008268。記述的比較であり、同一環境条件のマッチング、因果効果、等価性検定ではない。絶対重複値は標本深度に依存。既存のcore95、R-HDR volume、background-standardization、条件付き平均、予測はそれぞれ別の推定量。

Cの平滑化表現型周辺分布共通化は、観察された大きな表現型重複のため、全域年気候TV低下が数学的に小さく制約される。R3の整合性・感度検証として保持し、独立した第二の生物学的発見と数えない。背景の共通化はより狭い14移入地域の支持。地域に一般化しない。

## 3. R4：共有表現型空間内の頻度構成

主要な記述的結果は在来域の元のq20を下回る画像彩度頻度。13固定指標すべてを保持する。差の定義：各地域のtarget−referenceを計算し、移入地域の等地域平均から在来leave-out地域の等地域平均を引く。写真の現代的な頻度差であって、移入前後の実測差ではない。全重みの差を明記する（単位pp）。

| Species | Weight | Native target-reference | Introduced target-reference | Native-calibrated excess |
|---|---|---:|---:|---:|
|CA|record|+.2280|−2.1390|−2.3670|
|CA|observer|+1.0802|−1.6083|−2.6885|
|CA|depth16|+4.1797|−.7500|−4.9297|
|CV|record|−.9373|−4.4693|−3.5320|
|CV|observer|−.3940|−2.7793|−2.3852|
|CV|depth16|+.5490|−2.8294|−3.3784|

Equal-depth mean actual proportions: CA native target20.3906%, reference16.2109%, introduced target16.2500%, reference17.0000%; CV native target18.2855%, reference17.7365%, introduced target14.9916%, reference17.8209%. Threshold is from full native cohort, not necessarily 20% in any resampled reference. CA depth16 difference is partly the positive ordinary native regional contrast, not a direct −4.93pp reduction. Both halves negative in 18/50 CA and46/74 CV introduced regions, not every region. Empirical rank probability intro shift > native shift (half ties) .3365/.3813; 11/50 and4/74 below empirical native 5th percentile. Not prediction intervals or sampling uncertainty.

### Additional retrospective geography-weight audit (not a replacement of the fixed estimand)

All 201 regions retained. First take equal-region average within each species/range/TDWG1 category, then equal-category average, and subtract native from introduced; same weights and all 13 endpoints. Different native/introduced category compositions, not matched continents. This is a post-outcome aggregation sensitivity for geographic leverage, not a prespecified test or an improved causal estimate. Results below (record / observer / depth16, probability units for tails, native SD for means, squared native SD for variances and trace).

| Endpoint | CA | CV |
|---|---|---|
|mean chroma|.109922/.161346/.274586|.111486/.081588/.138520|
|mean angle|−.067755/−.075940/−.059329|−.040726/.004845/−.005140|
|mean outline|−.043805/−.033525/−.005422|.028612/−.008078/−.040031|
|variance chroma|.024428/.074676/−.100719|.025017/.059080/.084815|
|variance angle|−.038050/−.057257/.003240|.000587/−.032562/−.088781|
|variance outline|−.182919/−.110715/.013220|−.018274/−.033693/−.140377|
|low chroma|−.075461/−.091011/−.183927|−.037879/−.014271/−.018496|
|low angle|.007375/.012505/.006166|.015800/−.007813/−.012123|
|low outline|−.018144/−.020528/−.007036|−.019034/−.003487/.003310|
|high chroma|.016877/.033306/.072008|.028967/.031799/.051632|
|high angle|−.060430/−.056234/−.045620|−.008662/.007284/−.003180|
|high outline|−.023865/−.032983/−.013650|−.005790/−.021214/−.016778|
|trace|−.196540/−.093296/−.084259|.007330/−.007175/−.144344|

Low-chroma excess stays negative, but magnitude shifts substantially. CA introduced has 46/50 regions in TDWG1 Northern America, 4 in Australasia; CV 57/74 Northern America, 5 Africa,6 Australasia,1 Pacific,5 Southern America. CA native 29 Europe,10 temperate Asia,1 tropical Asia; CV native30 Europe,7 temperate Asia. A singleton tropical Asia native group for CA has +.3125 depth16 low-chroma contrast and strongly influences equal-category weighting. Never use −18.39pp as headline or consider all geographic categories well-replicated. Full equal-region estimates are retained as primary. The geographic imbalance and the lack of genuinely independent introduction histories cannot be resolved by weights alone.

Depth16 low-chroma target-reference by destination (not native-calibrated excess): CA North America +.2378pp (46), Australasia −12.1094pp (4); CV North America −2.7412pp (57), Africa −5.3125pp (5), Australasia −2.0833pp (6), Southern America −4.3750pp (5), Pacific +7.8125pp (1). The CA Northern America group is NOT lower than its directly sampled reference at this weight. This is decisive reason to describe a shared mean calibrated contrast rather than universal low-chroma depletion or convergence.

CA total covariance trace lower mean contrast in all original weights and omissions; depth16 −.116273, median/rank weak, category-balanced trace remains negative but angle-variance sign changes. CV higher mean/high-chroma tendency not robust to all original omissions. These remain secondary, no claim of species interaction or a universal bottleneck. All original 13 endpoints and contrary results remain in PR234 results.

## 4. Time and mechanism: new PR235 completed separately

PR232: same locations and 12-month alternatives; actual observation month reduces pooled climate overlap vs uniform-month reference all eight specifications, with region heterogeneity. Native-trained month-of-record model climate addition improves heldout score over calendar in both species. This is conditional observation timing, not validated phenology.

PR235 repaired run48495825216 success, all 161089 joint records. Fixed 1° primary/5° sensitivity from Part I, observer/record, S1 standardized WorldClim matched axes. Annual minus observation-month centered within-cell heldout chroma MSE, native training to introduced target:
| Grain/weight | CA gain [conditional block interval] | CV gain [conditional block interval] |
|---|---|---|
|1 record|.005943 [.001635,.010616]|−.000459 [−.011631,.012092]|
|1 observer|.002364 [.000428,.004549]|.018945 [.002875,.038390]|
|5 record|.006912 [.001927,.012047]|.031039 [.008144,.060763]|
|5 observer|.001522 [−.001344,.005445]|.044159 [.016348,.076442]|

CA primary annual loss .614247, observation-month .608304, approximately .97% reduction. CV primary annual1.569291, monthly1.569750, no gain. Six of eight pointwise intervals positive, dependent specifications, not multiple independent replications or multiplicity-adjusted. CA joint prediction intervals include zero; CV 5° improvement does not establish a robust joint gain above nuisance baseline. The coarse 5° within-cell contrast includes residual geographical structure. Direct native-introduced coefficient differences unresolved. No inference that climate accounts for the low-chroma tail-frequency contrast. No reopening grain search or refining to smaller sample. Historical PR230 and recent temporal decomposition remain distinct auxiliary evidence; no dated floral trait trajectory.

## 5. Scientific stopping point and adoption proposal

R3 main: climate distributions differ more than the observed flower phenotype distributions, relative to ordinary native-region variation, on the common 201-region support and full range.
R4 main descriptive: shared repertoire can differ in relative frequency; native-region-calibrated low-chroma mean contrast negative for both species in three original weights and all fixed omissions. Geographic heterogeneity, sampling imbalance and no independent replicate/uncertainty-based species comparison explicitly retained. CA variance and CV high chroma are secondary, not standalone evolutionary mechanisms.
Seasonal result supplies a distinct time-scale predictive observation, not a causal bridge from R3 to R4. Existing C/D1/D2 and local Stability/core95 results retained as diagnostic and uncertainty evidence. Original local R4 CV two-way CI includes zero, CA uncertain. Do not replace with historical stronger endpoint, reinterpret null as equivalence or assume low chroma change after introduction.
Close this two-species ecological comparison at the level of defensible observational findings. Separate ongoing cross-taxon ITV research PR236, not part of current adoption. Remaining scientific limitation is biological image/sex/stage validation and actual source population/evolutionary history, not an invitation to seek additional positive ecological models. No change to manuscript, figures, main, fixed original R3/R4, or source data.

Pinned evidence:
- [A–D2 completed](https://github.com/zuizui0223/azami/blob/77d99f43814a06bb66bbc1607868893005ddfef7/analysis/v5/PART2_SPATIAL_MARKED_SDM_TRANSFER_RESULTS_20261210.md)
- [Native regional TV](https://github.com/zuizui0223/azami/blob/e6747121ccd5ab4876116f373b509af283dabc76/analysis/v5/PART2_NATIVE_CALIBRATED_TV_CONTEXT_20261210.md)
- [R4 all endpoints](https://github.com/zuizui0223/azami/blob/2274f7cb8e8daf11e565d50426eedcaf9f28eec0/analysis/v5/PART2_NATIVE_CALIBRATED_REDISTRIBUTION_RESULTS_20261210.md)
- [Seasonal clock](https://github.com/zuizui0223/azami/blob/4364f760e96f1f915b8a095daea977e991e0e183/analysis/v5/PART2_SEASONAL_CLIMATE_CLOCK_RESULTS_20261210.md)
- [Matched seasonal hierarchy](https://github.com/zuizui0223/azami/blob/9c25477f14fd63483dccbc241036424b807273a1/analysis/v5/PART2_MATCHED_SEASONAL_HIERARCHY_RESULTS_20261210.md)
