# Part II：共通気候での形質分布予測 — 実行前固定設計

設定日：2026-12-14 JST。先行する地域MI検定は判定不能のまま保存する。本設計は、前検定の支持条件と結果を確認した後に選んだ**新しい推定対象**であり、独立採取した未使用データによる確認試験とは呼ばない。以下は新しい形質予測結果を計算する前にコードと同時に固定する。

## 1. 主予測・対象

2種それぞれについて、共通気候分布上で、気候を知ることによる3形質共同分布の予測改善が移入域で小さい。

原データの観察単位は既存の写真由来観察記録。観察者を読み込まず、観察者選別・1人1記録・地理間引きを行わない。既存のjoint-valid 161,089件を保持する（C. arvense在来45,875・移入40,577、C. vulgare在来30,560・移入44,077）。形質はCIELAB彩度、画像内の頭花軸角度、投影輪郭の縦横比。3形質が同一頭花に由来するとは限らず、母集団の無作為個体標本とも仮定しない。元5 CHELSA変数を全TIFFのSHA照合後に再抽出する。

地域対照の数、HDR新規性差、形質状態の区切りは使わない。移入域全体と在来域全体の、共有気候に重み付けした観測的予測性能を比較する。独立した複数の導入で再現したという推定対象ではない。

## 2. 気候だけで決める比較分布

5気候軸を等域重みで標準化し、生軸＋軸別5-knots cubic quantile spline＋全2軸積を使うlogistic modelで移入域確率pを推定する。class_weight=balancedで域の事前確率を等しくし、C=1e6、3000 iterations、tol=1e-9とする。気候のみの設計であり、新たな形質結果は使わない。

在来重みp、移入重み1−pを各域内で正規化する。数値上のpは[1e−8,1−1e−8]に制限し、全記録に正の重みを残す。この重みは推定されたoverlap targetであり、連続5次元分布の完全一致を保証しない。気候特徴量の平均balance、極端pの質量、記録ESS、5°空間block ESSを報告する。

## 3. 共同分布の予測と空間外評価

全球5°×5°の物理blockを、固定SHA seedで3foldへ割り当てる。種・域間で同じ物理blockは同foldとする。各foldの評価に同blockの訓練記録を入れない。気候・形質の距離尺度は、当該fold以外の在来/移入を等域重みで混ぜたq-weighted平均・SDで共通化し、評価形質を使わない。尺度は下記再標本化中は固定する。

- **無気候予測**：各域の訓練記録からq-weighted共同経験分布。
- **気候予測**：連続5気候の近傍512記録を使う共同経験分布。重みはq×exp[−0.5(d/h)^2]、hは512番目の距離。同距離の境界記録は全て含める。512件未満の訓練では全件を使う。形質の平均だけに回帰せず、3変量ベクトルを保持する。

kを結果に合わせて変更せず、モデル選択は行わない。近傍構造とqは固定した推定対象の一部である。近傍の地理block数、block ESS、気候半径、1blockのみの近傍が占める評価重みを公開する。近傍数が域間で同じでも、気候半径や学習標本数の影響は自動的には消えない。

損失は

\[
ES(F,y)=E\|Z-y\|-\tfrac12E\|Z-Z'\|,\quad Z,Z'\sim F.
\]

各域のOOF損失は、全foldの重み付き分子と分母を先に合計して求める。foldごとの比率の単純平均は使わない。

\[
S_r=1-L_{r,climate}/L_{r,baseline},\qquad\Delta=S_I-S_N.
\]

これは有限訓練標本・固定学習方式の予測改善率であり、ナット単位の相互情報量でも、その不偏推定量でもない。

## 4. 不確実性・数値精度・判定

全物理blockに独立Exp(1)重みを与える399回のweighted bootstrap。各反復で、訓練共同分布の確率・無気候基準・評価平均を再計算する。種・域・fold間で同じblock重みを共有する。q、距離尺度、fold、近傍構造は固定される。この区間は、これらの設計に条件付けた近似bootstrapであり、厳密な無作為化検定や全ての学習処理を再推定した区間とは呼ばない。5°blockで残る依存が完全に除かれる保証はない。

energy lossは、予測分布から独立に取った256対のMonte Carlo標本を用いて計算し、bootstrapの正規化定数は厳密に求める。同じ一様乱数を無気候・気候予測で共有する。各反復のMCSEを求め、6MCSEとfloat32距離保存の丸め誤差上限を外側に加えて5/95%点を取る。これは片側95%限界（並べると中央90%区間）。別seedの256対で点推定を照合し、差が6×合成MCSE＋丸め上限を超えた主指標は数値的未確定とする。小差で数値guardが大きければ未確定として残し、結果に合わせたk・気候区切り探索はしない。

種ごとの方向的判断は、以下を満たす場合だけ行う。

1. 気候重みのlogistic modelが収束し、含めた特徴量の最大balance SMD≤0.10、各域の評価block ESS≥8。
2. 一つの訓練blockだけからなる近傍が占める評価質量≤0.10、両域で満たす。この10%は事前の解釈制限であって、独立性や区間被覆を保証する閾値ではない。
3. 主指標の独立MC照合を通過し、下記補助学習条件との間で、MCguardを超えるΔの符号反転がない。
4. 在来Sの下側片側95%限界>0。Δの上側片側95%限界<0なら弱まりを支持、下側限界>0なら逆の予測を支持。区間が0をまたぐ場合は未確定。同等性・関係の不在とは解釈しない。

門を満たさない場合も効果量・区間を全て公開し、数値/地理支持/学習条件のどこが制限したかを分離する。2種に共通する弱まりは、両種が条件4の弱まりと条件1–3を満たした場合だけとする。

## 5. 事前に限定する補助検証

- **在来→移入の移送**：nativeの2foldで学習し、同じheldoutfoldのintroducedを予測。native-trained baselineとclimate predictionの両損失、移入自己モデルの両損失を保存する。周辺形質分布のshiftだけでも移送が悪くなり得るため、移送失敗を対応の反転や遺伝的機構の証明としない。
- **訓練量・被覆への感度**：主解析の他2fold訓練に対し、次の1foldだけを訓練に使う1設定を追加。評価点、q、距離尺度、k、MC列を主解析と共通にする。全記録は評価に残る。これは標本数差の補正・同数化ではなく、訓練地域構成と気候被覆も変わる診断。MCguardを超えるΔ符号反転があれば広い生態学的解釈を学習条件依存と限定する。
- **実装検証**：有限分布の厳密energyとの照合、境界同距離の扱い、平均が一定でも共同共分散だけが気候依存するケース、独立ケース、逆向きの強い対応と移送失敗を使う。新しい実形質結果を見る前に実行する。

時間的回復、導入前後のランダムな対応リセット、遺伝的選り分けと可塑性の識別はこの検定の結論に含めない。

## 出典・実行

- [Gneiting & Raftery 2007: proper scoring rules](https://sites.stat.washington.edu/raftery/Research/PDF/Gneiting2007jasa.pdf)
- [Roberts et al. 2017: spatial cross-validation](https://florianhartig.github.io/publications/roberts2017cross/)
- [Li, Morgan & Zaslavsky: overlap weights](https://www2.stat.duke.edu/~fl35/papers/psweight_final.pdf)
- [Præstgaard & Wellner 1993: exchangeably weighted bootstrap](https://sites.stat.washington.edu/jaw/JAW-papers/jaw-praest-93AP.pdf)

実装：analysis/v5/part2_climatic_prediction_core.py、part2_climatic_prediction_test.py、part2_climatic_prediction_checks.py。Workflow：.github/workflows/part2-climatic-prediction-test.yml。

元データ復元は既存のobserver-free loaderとCHELSA fullcoverage経路を再利用。秘密値・観察ID・生座標・記録別形質はartifactに含めず、許可した集計CSV9ファイル＋preflight/receipt JSONの計11ファイルだけを検証後に出力する。
