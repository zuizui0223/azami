# R4｜観察を固定した空間比較

[GitHub Actions](https://github.com/zuizui0223/azami/actions/runs/50011094131) ・ [解析](https://github.com/zuizui0223/azami/blob/b1fab67d074fefa46f126aba5e20d1fd52285050/analysis/v5/fixed_support.py)

移入域内の観察を、各種の在来年気候95%中心域の内側と外側に分類。CHELSA v2.1（1981–2010）5層、従来と同じ背景補正PCA-envを使用した。各種の在来平均・標準偏差で花冠彩度、画像上の頭花角度、輪郭比を標準化し、各区画の3つの不偏分散の合計を求めた。各比較は外側 − 内側で負なら外側で変異が小さい。

## 3通りの比較

1. varying は各解像度で両群に最低件数を満たす地域を選び直した。区画重み h は内側件数 × 外側件数 / 両側件数の和。CVの前回値と照合。
2. fixed は1°で両群が最低件数を満たす区画の観察だけを保持。上位区画にまとめた後で分散と h を再計算。観察集合が同一でも区画内外の構成や重みは変わる。
3. locked は各1°区画の重みも両側で共通に固定。各側の1°内の不偏分散に、上位区画の中で1°平均がどれだけ異なるかを加えた。区画平均の推定誤差を補正するため、上位区画内で合計1にした重みを w、1°内の不偏分散の和を v、件数を n とし、平均間分散から Σ w(1−w)v/n を差し引いた。独立観察を仮定した補正で、補正前は locked_naive。集団差の因果推定ではない。

change は varying と1°の基準値 base との差。support = varying − fixed、reweight = fixed − locked、aggregation = locked − base。3項を足すと change になる。この順序に依存する記述的分解で、reweight には標本分散の補正方法の違いも含む。fixed_change は観察だけを固定した変化。2°と5°はともに1°を基準に比較する。

minimum は各側最低2、5、10件。block は再標本化に使う10°または20°の区画幅。各種内で全手法、内外、空間幅を同じブロック抽出で対応させ3,999回復元抽出した。lo と hi は各差そのものの個別95%百分位区間。clusters は固定対象を含むブロック数。多重検定補正なし。種間差の検定、環境要因や観察者の追加調整は含まない。比較可能な地点は気候境界の周辺に偏りうる。

fixed_support.py と fixed_support.yml は実行ソース。元データ再計算には非公開入力が必要。fixed.csv と旧表 cv_parts.csv を用いて python fixed_plot.py で検算と図を再作成できる。NumPy、pandas、Matplotlib、Noto Sans CJK JP を使用。
