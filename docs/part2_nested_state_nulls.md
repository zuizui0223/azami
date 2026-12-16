# Part II ｜ 花型ごとの気候の中心と幅を区別する

[Actions 49771475800](https://github.com/zuizui0223/azami/actions/runs/49771475800) 成功。f27f36c1314611e86512b8269863cb631729bd07、artifact 16985951393、SHA256 d5657900e3bad7068e75234fa922fc304734cf3f38b1ad937895bbaf85e5a8e1。前回の集計144行の推定値、空間区間、帰無分布の分位点、両側それぞれの確率を許容差1e−9で再現。新規集計336行と状態別648行を照合。WorldClimでの感度分析であり、CHELSAの背景調整版とは区別する。

## 本文候補

In Cirsium vulgare, all 27 floral states occupied a broader range of annual climates in the introduced range. The same outcome occurred in 999 of 999 range-wide permutations with record weights and 996 of 999 with observer weights. Variation in log breadth ratios among states fell within the central 95% of all six permutation distributions. The small increase in variance among floral-state climate centroids exceeded expectations under range-wide randomization but was reproduced by preserving local state frequencies within 5° or 10° cells. Thus, the geographic distribution of floral states helped account for differences in their climatic centres, while the widespread increase in breadth was expected from the overall climate distributions and the observed state counts.

## 解釈と限界

CVは30,560＋44,077件、CAは45,875＋40,577件。以下はCVの年気候3軸。気候中心のずれは各域で花型の出現比率により重み付けした状態間分散 B で測った。ΔB は移入域から在来域を引いた差。中央値は999回の入れ替えから得た。

|重み|観測ΔB|全域中央値|5°中央値|10°中央値|観測27型の分散比の範囲|
|---|---:|---:|---:|---:|---:|
|記録|0.01861|0.00125|0.01941|0.01831|1.80–2.54|
|観察者|0.01904|0.00064|0.02051|0.01980|1.70–2.76|

全域でΔBの上側pは両重みとも0.001。両側化して指標別24条件でHolm補正したpは0.048で、999回の解像度の下限。5°・10°では上側p=0.397–0.849。前回の空間再標本化でΔBの区間はゼロを含む。地域構成が寄与し得るという解釈に限定し、ΔBの増加自体が地域をまたいで頑健とはいえない。ΔBの検定は全分散の増分を固定している。

対数分散比の標準偏差は記録0.082、観察者0.099。6条件で両側未補正p=0.426–0.784。均一性や等価性の証明ではない。27型同時比較では低彩度・中角度・中輪郭の拡大比が記録重みの全域で上振れしたが、5°・10°で再現しない（p_max 0.003、0.117、0.999）。観察者重み10°のみ中・中・中が下振れ（0.038）。設定を超えて残る特定型はない。写真由来の状態は遺伝的な型と同義ではない。侵入前後の追跡、進化や生理的耐性の検証は行っていない。

## Methods

We used WorldClim 2.1 monthly normals at 10 arc minutes for 161,089 observations with complete floral and climatic data. Within each species, the native 20th and 80th percentiles of chroma, image-referenced head angle and projected outline aspect ratio defined 27 joint states. We standardized five annual climate variables against native records (mean and standard deviation of monthly temperature, annual precipitation, precipitation seasonality calculated as 100 SD/(mean + 1) across months, and mean solar radiation). We scaled the first three native principal components to unit native variance and used the sum of variances as climatic breadth. Precipitation seasonality was also studied separately. These estimates describe occupied climates without adjusting for environmental availability. Record weights and equal total weight per observer within each range were evaluated separately.

We permuted complete floral state labels within each species and range either across the entire range or within 5° or 10° cells (999 draws per setting). All permutations preserve range-specific unweighted state counts. Spatial permutations also maintain local counts. Observation weights and climate values stay at their original locations. These are conditional randomization benchmarks, with possible residual observer dependence. The broadest shuffle deliberately removes spatial structure in state frequencies. A pattern reproduced under this benchmark does not require that structure. Results from nested permutations are dependent and do not quantify causal geographic effects.

We compared the number of states with introduced/native breadth ratio above one, the population standard deviation of log ratios across the 27 equally weighted states, and the difference in between-state centroid variance. A larger dispersion indicates greater heterogeneity among ratios. For individual states we centered and standardized each log ratio using the observation and all 999 permutations symmetrically. Each observed absolute standardized deviation was compared with the maximum absolute deviation over all 27 states per randomization, including the observation in the reference distribution. The resulting p_max controls the within-setting family under the joint randomization null. We computed two-sided permutation probabilities as twice the smaller inclusive tail, capped at one, and Holm-adjusted these over the 24 species × climate measure × weighting × shuffle settings for each summary metric separately. These analyses are exploratory. The two grid sizes are conditional benchmarks, not independent studies.

## Reproduction

Run validate.py then figure.py in this folder with pandas, numpy and matplotlib. The archives previous.zip and new.zip are original aggregate outputs. Local files nested.py and spatial.py correspond to analysis/v5/state_nested_null.py and analysis/v5/state_spatial_climate.py in the project. The original-source run requires the project workflow, including the protected input data. No individual records are included. The CSV degree code 0 denotes shuffling across an entire range. All27_count counts the permutations in which all states have ratios above one.
