# 頭花姿勢の3分類と降水量（追加探索、2026-12-07）

[設計](../../ORIENTATION_TYPES_DESIGN_20261207.md)・[文献台帳](LITERATURE.md)。Run [47837928372](https://github.com/zuizui0223/azami/actions/runs/47837928372), job 146693657722, source commit 02bcf58f21a5e53454923d64bca7133a76223b74、成功。元のS1 receipt/入力ハッシュ、3合成テスト、元Result2の全5軸角度係数（両粒度）一致。Artifact 16068230784 v5-part1-orientation-types-aggregate, 83033 bytes, API digest sha256:2ec3c9d7a1b3c002165ab1eb2927244384443b9cd370a808d66602fa4396fc06 (ZIP実体の独立ハッシュ未検証)。ログ表示精度で52組の3姿勢係数の和=0、12組の頻度の和=100、12組の多項ロジット限界効果の和=0を独立照合。全5軸・3閾値・全スコープの表はartifact、ここは降水量中心のログ抜粋。凍結済みPart Iとポスターは変更なし。

## データ
元157822適格観測から同じ適格分類群・格子を抽出：1° 63分類群/7117セル/153843観測、5° 31/814/132998。個々の観測の代表角度を0–<45/45–<135/135–180°に分類してからセル頻度を計算。分類群等重み、セル等重み。角度の中央値の分類ではない。全分類群で上/横/下は1° 33.456/58.153/8.391%、5° 33.103/58.416/8.481%。横向きのカテゴリー幅は90°で上下の45°の2倍であり、頻度だけで機能的優位とはしない。30/150・60/120固定感度。

## 年降水量+1 pooled cell SDの偏回帰（他4軸調整、pp）
|推定対象|粒度|上向き|横向き|下向き|
|---|---|---:|---:|---:|
|元Result2と同じ分類群ペア内|1°|-2.959 [-5.650,.874]|+.906 [-3.333,4.294]|+2.053 [-1.215,5.607]|
|同上|5°|-2.862 [-6.441,.829]|+.577 [-3.448,5.093]|+2.285 [-.199,5.061]|
|分類群内全セル|1°|-.798 [-2.852,1.300]|+1.039 [-.907,3.058]|-.241 [-1.875,1.370]|
|同上|5°|-2.284 [-6.607,.156]|+1.326 [-1.188,5.903]|+.958 [-.523,2.938]|
|分類群内・20°地域内|1°|-.393 [-3.490,2.651]|+1.076 [-1.320,3.577]|-.682 [-2.941,1.676]|
|同上|5°|-4.390 [-9.256,-.017]|+4.965 [.669,9.295]|-.576 [-3.558,2.769]|
|分類群内・5°節対応29種|5°|-2.390 [-4.739,-.248]|+1.387 [-.942,4.310]|+1.003 [-.378,2.418]|
|分類群内・5°主要節等重み22種|5°|-4.987 [-11.455,-.413]|+3.097 [-1.405,10.876]|+1.890 [-.892,3.791]|

Pointwise 95% taxon bootstrap intervals, not simultaneous. Centered-bootstrap p and percentile CI not exact inversion; e.g. regional 5° up p=.0595 even CI barely excludes zero; section-weighted up p=.0729. No new confirmatory significance declarations. Multinomial weak-ridge point check agrees (all reference 1° -.870/+1.100/-.230, 5° -2.517/+1.580/+.937). Regional 5° 30 taxa/771 cells: horizontal +4.965, mapped 28/748 +5.190 [1.875,9.069], section-weighted 21/413 +5.449 [-1.397,14.636]. Regional centering conditions on geographical blocks, not equivalent to spatial autocorrelation correction. At least five observations per cell sensitivity 5° 21 taxa/547 cells: up -2.066, horizontal +.924, down +1.142, all pointwise intervals cross zero. Do not select a regional or mapped scope solely because a pointwise interval excludes zero.
Original paired continuous angle beta +.117065/+ .182860 recovered exactly. Pair-based 60/120 up change -3.696/-3.730 pp, intervals just negative, but 30/150 up nearly zero and primary 45/135 intervals cross zero. Strict 150° down positive pair point estimates +1.701/+1.996, intervals cross zero. Across all thresholds, no stable downward-class support. Taxon-centered continuous angle +.0093/+ .1345, distinct estimand.

## Ecological interpretation
The most defensible directional result is that rainier locations tend to have fewer upward-oriented observations; the destination category is not uniform. The regional 5° comparison suggests increased horizontal rather than increased downward fraction, consistent with rain avoidance–pollination compromise in Yu and Nakata. Descriptive contrast within northern American historical Onotrophe (12 taxa, +3.379 down, +1.067 horizontal) vs western Eurasian traditional Cirsium (10, +.351 down, +9.648 horizontal) suggests possible heterogeneity, but all respective intervals cross zero; no formal interaction test and regions/confounding differ. No individual transition, morphological selection, rain-specific causal response or proof of actual 3D posture. Annual rain is not flowering-season rain; photographic projection, pose, selection/phenology and shared spatial history remain. Frozen main results are unchanged; do not replace original continuous result with a favorable cutoff. Next work only if requested: validate orientation labels against true posture and flowering-season weather, investigate shape/pollen protection alternatives. No added community variables or PGLS.
