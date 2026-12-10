# R3・R4 最終報告仕様 — 2026-12-10 JST

状態：著者の「先にR3、R4を確定したい」という指示に沿った報告仕様固定。ここで固定するのは本文の問い・推定対象・採用数値・図4/5・補遺であり、探索的な結果を事前登録済みの確証に変えることではない。旧R3の原R hypervolumeとPR216のR4主解析を保持する。PR218 A/BをR3の非条件付き比較および連続分布の主要な補強として採用し、R4の頻度問題と入れ替えない。追加解析・閾値選択は行わない。画像監査は別タスクとして保留、本文の報告仕様固定の前提条件にしない。ただし独立測定検証が未完了であることはMethods/Discussion/SIに明記する。

## 共通の主問題

種が占有する気候空間の違いは、その種内の表現型空間の違いをどの程度伴うか。

- Part I: 242分類群の階層的形質変異と部分的な気候関連。
- R3: 気候空間の分化に対して表現型空間はどの程度共有され、観測された気候の広がりはどこに位置するか。
- R4: 共有された表現型空間の内部における分布・相対頻度の差は、地域的にどの程度現れるか。
- 気候ニッチの重複・体積、観測気候分布の密度重複・共分散trace、形質HDRの幾何学的共有、形質TPDと頻度を区別する。同じ尺度の再現値として扱わない。

資料：野生記録297622、三形質完全観察161089（CA45875/40577、CV30560/44077、在来/移入）。角度・彩度C*・投影輪郭は写真由来観測指標で個体の真の形質や同一頭花とは限らない。

## R3 — Climatic displacement accompanied by extensive sharing of observed floral phenotype space

採用する三つの証拠（この順序）：

**1. 原R3：形質空間の方向性共有。** 元の背景補正PCA-env climate core95とR hypervolume（R4.4.3/hypervolume3.1.7、1°格子中央値、h=.5、95% HDR、原97.5%区間）を保持。移入域のnative-core外の形質体積のうち在来形質HDRとの共有率：

| Species | Directional trait-volume sharing | Original 97.5% interval | Introduced/native observed 5D climate volume ratio | Original 97.5% interval |
|---|---:|---|---:|---|
| CA | .983080 | [.933868,.991435] | .911608 | [.493580,1.707838] |
| CV | .815296 | [.731371,.919933] | 2.158066 | [1.072585,3.466215] |

格子コホート全native/introduced CA1366/860 CV1113/1139、外側形質格子30/190。元の背景補正外側質量 .188/.440、raw観察のcore外/native TPD .950650/.956007。後二者はそれぞれ別分母。地域Stabilityはraw core外のCA10070/10182、CV12175/13536（200km背景）。したがってcore外は「未経験の新規気候」とは書かない。CAの気候体積拡張は未確証、両種の体積拡張を主張しない。

**2. PR218 A：非条件付き気候・形質の同一次元比較。** 全161089観察を同じ支持で比較。年気候PCA3、撮影月周辺の気候3、表現型3、元の固定スケール・Gaussian h=.5/.25 feature-space lattice。地理格子代表値への集約なし。主値は元のrecord weight、observer weightとdepth16は固定感度。

| Species | Weight | Annual3 overlap | Photographed-month3 overlap | Trait3 overlap |
|---|---|---:|---:|---:|
| CA | record | .248017 | .504267 | .954772 |
| CA | observer | .247749 | .471237 | .953000 |
| CA | depth16 | .219299 | .436131 | .547826 |
| CV | record | .380468 | .496316 | .937607 |
| CV | observer | .380034 | .481996 | .947698 |
| CV | depth16 | .269066 | .351499 | .537101 |

固定depth16の移入地域（CA50/CV74）すべてでtrait>annual, trait>monthly。比較対象の在来leave-region-out（CA40/CV37）にも概ね同方向。depth16 native trait>annual CA38/40 CV36/37、trait>monthly CA35/40 CV27/37。標本深度を揃えても順序が残るという記述結果で、独立124試験ではない。絶対overlapはdepthで大きく異なり、等価性や導入起因の変化を証明しない。気候も形質も観測分布であって背景補正ニッチではない。全域の比較にsampling CIなし。

**3. PR218 B：連続形質近傍での気候分散分解。** 8ソフト参照点より直接的な全観察lattice partitionを採用（PR228は地理構造感度）。全域annual5でwithin >99%（全8通りのspecies×range×weight）、monthly3でwithin 95.07–98.73%。固定native尺度のcovariance traceで導入域−在来域の差を分解：

| Species | Climate | Weight | Total difference | Within difference | Between difference |
|---|---|---|---:|---:|---:|
| CA | annual5 | record | 2.108233 | 2.118750 | -.010516 |
| CV | annual5 | record | 8.347018 | 8.292854 | .054164 |
| CA | photographed-month3 | record | .874939 | .883311 | -.008372 |
| CV | photographed-month3 | record | 1.813736 | 1.827787 | -.014051 |

全12仕様のtrace差は正、within成分の算術比は最小.984372。負のbetween差でwithin/totalが1を超える場合もある。図で割合を100%に打ち切ったり、導入で個体の許容範囲が拡張したと書いたりしない。写真測定、条件付き平均分散、平滑化、観察分布の差に限定。PR228は主距離縮小率全8区間に0、conditional HDR体積比.894–.971（CA移入質量.407）。冗長性・等価性の証明ではない。

## R4 — Local and pooled estimates of phenotypic redistribution within represented climatic space

**比較対象を一つに固定する。** PR216採用のregional Stability・200km背景。同一TDWG1地域×20°block内、反対群100km以内の対称支持にあるnative core95内/外の全観察を保持。各層/群/観察者等重み。格子平均や1対1の格子マッチで形質を集約しない。CA6521/6711・10 blocks、CV8572/6088・16 blocks。全native q20/q80、連続経験CDFとGaussian TPD h=.5、全24イベント/平均・三形質。主指標は連続TPDのmean local TVとpooled mixture TV、符号の説明は固定低彩度イベントと全三形質CDF。

| Species | Mean local TV [conditional block interval] | Pooled TV [conditional block interval] |
|---|---|---|
| CA | .250141 [.169859,.343481] | .103418 [.085902,.238679] |
| CV | .330697 [.237550,.440879] | .098304 [.096731,.220031] |

全28固定仕様でlocal>=pooled。凸性による一般的な不等式であり、その成立を独立な発見・有意差・真の地域相殺と主張しない。差の大きさは記述的（局所小標本、有限標本TV上方バイアス）。最小層/群CA21/1、CV5/3。TPD bootstrapは条件付き点別区間で、二方向cluster区間とは別。TV>0を分布同一性棄却とは書かない。

| Species | Low-chroma frequency core interior -> exterior | Signed difference | Conditional block 95% interval | Two-way block/observer 95% interval |
|---|---|---:|---|---|
| CA | .179472 -> .184978 | +.005506 | [-.044014,.048423] | [-.048217,.059228] |
| CV | .191264 -> .137965 | -.053298 | [-.121704,-.000167] | [-.122939,.016342] |

CVの低彩度減少は探索的な方向候補。両背景でobserver点推定負、同じ支持のgeo調整もほぼ同じ。ただしtwo-wayは0を含む、record仕様でも不確実。全24指標で全仕様に頑健な確証なし。CV all-core benchmark -.061777、two-way [-.117617,-.005937] は補遺の固定別支持であり主値と置換しない。CA all-core -.002268不確実。旧30/146格子対・低彩度20.26→10.87%は歴史的感度に残す。Expansion/Pioneeringは背景による符号変化または支持不足。個体適応度、方向性選択、安定化選択、種差は推定していない。

## 図4・5 固定構成（新しい作図の仕様、既存SVG/PDF未変更）

**Figure 4 — Climatic displacement and sharing of observed floral phenotype space.**
- a: 元の背景補正PCA-envの気候占有とnative core95境界、両種。元推定量・分母をラベルに残す。
- b: 元の3D R hypervolume形質幾何と方向性共有率、原97.5%区間。セル中央値／HDR体積と明記。気候体積比はResults本文に残す。
- c: PR218 A 同一3次元・全観察の密度重複、両種×年/撮影月周辺/形質、record値を主にobserver感度を記号で併記。depth16の全域数値はSI。124地域とnative calibrationは本文/図注に記載、地域全表はSI。
- d: PR218 B 気候traceの範囲間差（上表4行のrecord年5D・撮影月周辺3D）。withinとbetweenの符号付き成分を共通軸に示す（負は0より左、total marker）。点推定のみ、CIなし。年3D・observer・全12算術表はSI。図4を追加R5にしない。

**Figure 5 — Local and pooled phenotypic distribution contrasts.**
- a: 両種×全三形質の連続経験CDF（native尺度、core内/外2線）。固定q20/q80と低彩度イベントを位置づける。全周辺KDE/符号付き密度差はSI。
- b: 主支持の3D mean local TV vs pooled TV、両種の元条件付きblock区間。数学的なlocal>=pooledを図注に明記。
- c: 主支持の低彩度頻度差（CA/CV）、条件付きblockとtwo-way区間を両方表示。探索的焦点例と明記、星印による確証表現なし。
- 全元図と旧結果を保存。新図のレンダリングは別工程。図番号1–5のまま。

## 補遺の固定範囲
A: 元R3の全感度・幾何・地域Stability分類・depth/observer/annual5感度・native leave-region-out。
B: 連続分解の全12比較、単形質・2形質、PR228地理ペア/soft anchor、PR218 Bの撮影月周辺関連（CV within-range MSE改善4.86/2.51% record; 2.84/1.93% observer）、PR223月気候によるfrequency予測の限定的改善。原因とは扱わない。
C: 固定R4全24イベント、CDF/KDE、product-marginal、all-core、背景/weight/geo、歴史的格子対、分散/eligibility、Expansion/Pioneering支持。
D: 反証・識別限界。PR225 SDM relative intensity予測改善、PR225/226 mark予測不支持、PR224/227共通支持失敗、PR218生物相・隔離・収斂不確証、その他従来の機構不支持。成功だけを選択しない。
E: 観測・測定限界。画像監査の現状・元のpilot・性/段階/カメラ条件・任意欠測bounds。独立同一頭花検証未完了。R3/R4の報告仕様を先に固定し、測定監査結果を得たと主張しない。

## 停止規則・証拠リンク
これ以上のR3/R4モデル、帯域、気候変数、マッチ閾値、P値family探索を行わない。新しい主張のために標本支持や原推定対象を切り替えない。結論は「環境分布の違いに比して観測花表現型の広範な共有があり、気候trace差は主として類似表現型近傍内の成分に位置する。局所の頻度構成差は観察されるが一般化した方向は確証されない」。既存遺伝変異からの適応はDiscussionの仮説のみ。
出典は [Part II統合の証拠台帳](V143_PART2_INTEGRATION_NOTE_20261210_JA.md) の固定commit参照、[原R3ロック](https://github.com/zuizui0223/azami/blob/fcc5d8fbebdf65fb8d15b72d1f5e7fab65afb1e9/manuscripts/v5_two_part_20261126/RESULT3_LOCK_RESULT4_BRIDGE_20261203.md)、[最終方法ロックPR216](https://github.com/zuizui0223/azami/blob/fcc5d8fbebdf65fb8d15b72d1f5e7fab65afb1e9/analysis/v5/PART2_FINAL_METHOD_LOCK_20261209_JA.md)。
今回の確定はPR229の報告仕様と英文本文に限定する。main、著者側Word、既存図、旧解析、制限データを変更しない。すべて同じ観察資料を広く共有し、独立再現実験ではない。
