# Part II ｜ 花型ごとの気候幅を地域内の入れ替えと比べる

[実行 49770230123](https://github.com/zuizui0223/azami/actions/runs/49770230123) 成功。入力コード 2d439d11ada431d3a053b732937fcd04062317d5 の analysis/v5/state_spatial_climate.py。成果物 16984679335 SHA256 49b5d40946ba1fe1f6c5a0ebca461c16c1de38e29ad87e33aa1405241a47a322。元のCHELSA bio01は取得不能。今回の実測結果にはWorldClimのみを使用した。前回のCHELSAの利用可能性調整済み推定量の区間ではない。別の気候データで同じ観察資料を再解析したため、生物学的な独立反復でもない。

## Results

Using WorldClim normals for 161,089 observations, we found greater multivariate climatic variance in the introduced range of Cirsium vulgare under both record and observer weighting. Spatial multiplier intervals for this difference were positive at both grid sizes. In C. arvense all four intervals spanned zero. In C. vulgare, within-state variance accounted for 99.39–99.45% of the estimated difference. The spatial intervals did not establish a lower bound of 99%. All 27 states occupied broader climates in 95.0–97.3% of spatial multiplier draws and in every within-cell permutation. The increase in variance among state centroids fell within the central 95% of each permutation distribution. Thus regional differences in climate occupancy and the local frequencies of floral states were sufficient to reproduce the all-state pattern under random assignment within cells.

## 読み方

CVは在来30,560、移入44,077。CAは在来45,875、移入40,577。観察者重みは域別に各観察者の総重みを同じにした。表はCVの年気候3主成分の分散和。差は移入域−在来域。区間は各999回の空間ブロック重み付けの中央95%。27状態すべてで正となる反復割合と、各状態の有意性は異なる。入れ替えは域・種・セル内で3形質の組を一括で移し、地域ごとの花型件数を維持する。格子間の選り分け、微環境、観察者差を否定できない。4設定は独立した反復ではない。

|重み・格子|総分散差 [区間]|状態内分散差 [区間]|全27状態が正の反復割合|状態間分散差の入れ替え上側p|
|---|---|---|---|---|
|記録 5°|3.381 [1.331, 4.785]|3.362 [1.313, 4.744]|97.3%|0.849|
|記録 10°|3.381 [0.846, 4.906]|3.362 [0.843, 4.897]|95.0%|0.397|
|観察者 5°|3.146 [1.037, 4.693]|3.127 [1.028, 4.666]|96.4%|0.734|
|観察者 10°|3.146 [0.692, 4.827]|3.127 [0.696, 4.812]|95.4%|0.621|

降水季節性単独ではCVの状態間分散差も4設定で正。入れ替え上側pは記録5°/10°で0.561/0.047、観察者で0.145/0.052。多重補正前の探索結果で、強い選り分けの根拠は限定的。CAでも降水季節性の幅は27状態すべてで点推定が正。種差は複数気候軸を合わせた場合に目立つ。種間差自体は未検定。

## 再検証

作業用ファイル名 spatial.py はリポの state_spatial_climate.py と同内容。元資料の再計算にはリポの実行環境を用いる。集計表の検算と図は同梱のsummary.zipから python check_wc.py、python plot_wc.py の順で再現できる。python test_spatial.py は模擬データ試験。必要なパッケージは numpy, pandas, scipy, matplotlib。
## Spatial validation of floral-state climate breadth

This independent sensitivity analysis uses WorldClim 2.1 monthly normals at 10 arc minutes, sampled at the recorded locations. The SHA256 digests of the source archives are checked against analysis/v5/seasonal_exposure.py. We retain observations with finite three-trait and climate data. Native 20th and 80th percentiles of each trait define 27 joint states. Support counts are in support.csv. These are contemporary range contrasts. No date matching is imposed.

The five annual variables are mean and standard deviation of monthly mean temperature, annual precipitation, 100 times the population SD of monthly precipitation divided by (1 + mean monthly precipitation), and mean solar radiation. Variables are standardized using the native records of each species. The first three native principal components are scaled to native unit variance. We also examine precipitation seasonality alone. We use raw occupied coordinates without climate smoothing or correction for environmental availability, under both record weighting and equal observer weighting within each range. The resulting dT and dB values cannot be pooled with the previous CHELSA estimates.

For each range we assigned records to 5° and 10° latitude–longitude cells aligned at zero. For each of 999 draws we gave each occupied cell an independent unit-mean exponential multiplier, shared across all its records, and renormalized within range. Endpoints are the 2.5th and 97.5th percentiles. These conditional intervals retain the original phenotype cuts, climate axes and initial observation weights. Angular cells vary in area. Occupied cells are not necessarily independent populations. Effective cell count is inverse Simpson concentration of the adjusted mass. Repeated observers spanning cells are not independently resampled.

Separately, we permuted complete phenotype labels 999 times within each species, range and cell, holding record positions, climate values and weights fixed. This maintains unweighted local counts, but weighted masses may change. Upper and lower randomization probabilities use inclusive ranks with a +1 correction. The null allows geographic turnover in floral composition. A high within-state share or all-positive point pattern may occur under this null. Neither constitutes evidence for a biological mechanism by itself.

T is total variance, B the between-state centroid component, W=T−B and R=100B/T. Differences are introduced minus native. The minimum ratio is the smallest introduced/native variance ratio among the 27 states in each draw. The joint positive frequency counts draws with all ratios above one. For a positive difference in T, a negative ΔB−0.01ΔT means the within-state contribution exceeds 99%. This exploratory threshold was motivated by the observed result. The intervals are pointwise across metrics and specifications. The minimum is recalculated across all states on every draw. These tests concern occupied climatic distributions and cannot identify individual plasticity, physiological tolerance or change through time.
