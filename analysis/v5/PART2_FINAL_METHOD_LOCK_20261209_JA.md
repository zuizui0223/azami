# Part II 方法確定（2026-12-09）

目的：環境空間の変化に対して、現存する種内表現型空間の範囲と、その内部の相対頻度がどのように対応するか。R3（空間の共有）とR4（内部の再編）の二問だけを主本文に置く。これは解析後の報告仕様固定であり、事前登録・独立確認ではない。追加のモデル、閾値、変数、重み、帯域、検定ファミリー探索を終了する。既存の否定結果と補正をすべて保持する。

## 共通資料と解析単位
- セイヨウトゲアザミ (Cirsium arvense, CA) とアメリカオニアザミ (C. vulgare, CV)。WCVP/TDWGにより在来と明示的な移入を判別した野生観察297622件。気候参照は既存の観察者・格子等による重複除去144178件。三形質適格の観察は161089件（CA在来45875/移入40577、CV在来30560/移入44077）。観察IDは個体IDではない。
- CHELSAのBIO01、BIO04、BIO12、BIO15、RSDS。画像由来C*（色素量ではない）、画像鉛直基準の頭花角度（重力基準ではない）、投影輪郭。観察内で集計された頭花測定、同じ頭花であるとは限らない。R3の格子コホートとR4の観察コホートは別の推定対象。欠測補完なし。
- 年間気候のnative core95は既存の背景補正PCA-env占有密度の95%高密度コア。コア外は周縁的/低代表性気候であり、未経験気候、生理的ニッチ外、真のpioneeringと同義でない。R3は旧格子中央値ラベル、R4は旧raw参照への個々の観察気候投影。現存在来群は祖先ではない。

## R3 主解析：原R hypervolume
原 [RESULT3_LOCK_RESULT4_BRIDGE_20261203.md](../../manuscripts/v5_two_part_20261126/RESULT3_LOCK_RESULT4_BRIDGE_20261203.md) のR 4.4.3 / hypervolume 3.1.7、1度格子中央値、在来尺度 Gaussian h=.5、q=.95、原108比較と地理ブロック再標本化の97.5%区間を変更しない（runs 46106255971/46109779446）。全在来/移入格子数 CA1366/860、CV1113/1139、コア外形質格子30/190。主指標は在来との交差体積を移入コア外側体積で割る方向性共有率、CA .983080 [.933868,.991435]、CV .815296 [.731371,.919933]。全移入/在来の5次元気候体積比 .911608/2.158066、Jaccardと原区間も保持。異なる対象・次元を直接の対比検定としない。原等数サンプリング・境界包含・地理保留感度をSI。Python raw観察TPD/KDE（.950650/.956007）、同一対象の3次元気候/形質比較と撮影月平年曝露は補助、原R値を置き換えない。

地域的気候文脈：既存のecospat 4.1.4（regional PCA、R=100、th.sp=0、th.env=0）、元の5軸、TDWG level1、各地の占有地点200km以内のWCVP陸域背景、面積補正、全WCVP背景を感度。S/E/Pの定義と支持は [PART2_REGIONAL_NICHE_DESIGN_20261209.md](PART2_REGIONAL_NICHE_DESIGN_20261209.md) に従う。原R3の置換や地域別超体積の再探索ではない。原rawコア外の約98.90/89.94%が地域Stability（200km）である。観察数と密度質量を混同しない。

## R4 主解析：観察レベルの局所頻度差
[PART2_REGIONAL_R4_OBSERVATION_DESIGN_20261209.md](PART2_REGIONAL_R4_OBSERVATION_DESIGN_20261209.md)、[結果記録](PART2_REGIONAL_R4_OBSERVATION_RESULTS_20261209.md) を採用。原格子対に限定しない。
1. 主比較は地域Stability内の在来core95内/外、200km背景。元の各観察の気候を固定地域gridに投影。比較は同一TDWG地域×20度block内、反対群が100km以内に存在する対称的支持。全該当観察を残し、一対一マッチや形質中央値への集約をしない。主支持 CA6521/6711 (10 blocks), CV8572/6088 (16 blocks)。
2. 各地域層・各群を等重み、各群層内の観察者も等重み（観察者内の記録に分配）。観察均等重みを感度。種別に元の全在来観察の平均/SDとq20/q80を固定。連続形質を打ち切らない。24既存指標（3平均、9低中高の周辺頻度、12二形質同時イベント）、各形質の連続経験CDFを記述表示。符号付き頻度差は群の加重確率の差。共通尺度のCDFを主図とし、低彩度は探索から得た焦点例。選択曲線や選択勾配を主解析としない。
3. 既存の同じ空間ブロック再標本化（条件付き点別95%区間）と二方向block/observerクラスタ区間を併記、地理距離（最寄りの観測在来地点までのlog距離）調整を同じ支持で感度。二方向推定の追加条件は歴史的raw.fit（各10クラスタ以上・有効共分散）。各群20観察と8block未満は区間なし、各群20観察と3block未満は記述支持も不足。新規P値や補正ファミリーを作らず、以前のHolm・オムニバス失敗を保存。点別区間だけで確証としない。
4. 固定の副比較：全core95の同設計ベンチマーク、全WCVP背景、S–E/S–P。Expansion/Pioneeringは支持不足/背景依存で方向未確定。別支持間で係数や有意性を比較し種差を推論しない。CV within-Stability主効果 −.053298（block区間 −.121704〜−.000167、二方向 −.122939〜.016342）。CA +.005506、未確証。全仕様で頑健な指標なし。本文はこの不確実性を含める。

## SIの範囲（既存解析のみ）
- R3：等数・地理保留・帯域等の原感度、raw KDE/TPD、開花期気候の補助比較。
- R4：旧地理格子対（PR178/184/213）、在来周縁（PR179/213、同じ気候変位の直接比較は支持不足）、既存の一次・二次頻度曲線と全Holm結果、PR214分散/二乗偏差分解。地域・重みの違う推定対象であり、主解析に昇格しない。
- 機構反証：在来気候からの転移予測不成功、地域外/観察者検証の限定的効果、地理・開花期・供給源支持不足、擬似移入対照不成立。まとめて一つの説明・反証節に限定。
- 測定過程：PR215 eligibilityとworst-case bounds（全符号未同定）、彩度のみ適格な観察の既存群への追加感度 run48314334532（CV低彩度差は負のまま、CA不確実）。旧PR213/214/V19支持の診断であり、最新地域Stability主解析の直接検証ではない。独立人手参照、真の花色、開花段階、観察適格性の検証は未完了。原稿ではこの限界を明示。

## 報告と停止
R3: Extensive sharing of contemporary native phenotype space across shifts in climatic occupancy.
R4: Species-specific, scale-dependent evidence of phenotypic redistribution within occupied climatic space.
ここで方法を固定し、本文Methods/Resultsと図4/5に進む。新規モデル、閾値変更、再マッチング、追加の選択タイプ探索をしない。元の不支持・不成立・欠測と推定対象を保持。新しい知見の追加には独立した測定参照、既知の供給源、繁殖成績/適応度、導入・定着史等が必要。既存遺伝変異、選択、適応速度、侵入成功の因果効果は推定していない。方向性/安定化/分断選択との類似は考察の仮説のみ。主本文はR3/R4の二つ、SIは防御・感度の役割に限定。main、著者側Word原稿・図、制限データは変更・公開しない。

## 著者指示によるTPD補完（2026-12-09、PR216）
TPDをPart IIの確率論的な統一枠組みとして明示する。詳細は [PART2_REGIONAL_TPD_DESIGN_20261209.md](PART2_REGIONAL_TPD_DESIGN_20261209.md)。この補完は既存の気候分類、比較対象、形質標準化、重み、原R hypervolumeを変更しない。新しい気候モデルや選択タイプの探索ではない。R4の新規TPD推定は run 48318146385 の実データ検証が完了するまで結果・採否を確定しない。

### R3：形質空間の範囲と確率分布の共有
- 幾何学的主指標は原R hypervolumeの方向性体積共有率（CA .983080, CV .815296）。原解析単位は1度格子代表値であり、確率質量の共有率ではない。
- 相補的な確率指標は、既に検証済みのraw観察レベルのTPD重複（CA .950650, CV .956007）。同一種内の現存在来群と移入域のraw core95外群を、在来SD尺度、Gaussian h=.5で比較した値。格子超体積と母集団・推定対象が異なるため、二つの共有率を同じ推定値の再現または直接の差の検定として扱わない。
- 幾何学的共有は利用可能と観測された形質範囲、密度重複はその分布質量の共有を示す。どちらも95%信頼性、適応度、真の遺伝変異や祖先の同定を意味しない。

### R4：形質確率分布の再編
- 既存の地域Stability内core95内/外、同一TDWG地域×20度空間ブロック、対称100km支持、全適格観察、200km背景を固定。各層・各群および観察者の等重みを主仕様とする。
- 各地域層s、気候群gの3形質ベクトルzの加重Gaussian KDE p_gs(z) = sum_i w_i K_h(z-z_i) を推定する。群・層ごとに重みの総和は1、h=.5は元のV19から固定、密度は全形質空間で正規化。これはTPDの数学的枠組みを自作Pythonで実装するもので、R TPDパッケージの実行結果とは区別する。
- 主となる密度指標は層別TVの等重み平均 mean_s[0.5 integral |p_Xs-p_As| dz]。同じ層を等重みで混合した分布のTV = 0.5 integral |mean_s(p_Xs-p_As)| dz を併記する。厳密積分では後者は前者以下である。両者の差は符号付き分布変化の地域間相殺と整合するが、機構・因果の分解ではない。数値積分誤差も点検する。以前のV19のTV .128642/.119628は統合TVであり、層別TVの平均ではない。
- 各層の周辺KDEの積をq_gs(z)とすると、p_Xs-p_As = (q_Xs-q_As) + [(p_Xs-q_Xs)-(p_As-q_As)]。前者は周辺分布のみの再編、後者は非積構造の差を表す。絶対値積分は一般に加法的でない。非積成分が非ゼロであっても、形質間依存性の変化・相関の変化・選択の証明ではない。独立性帰無検定として扱わない。
- 既存の24指標（3平均、9周辺イベント、12同時イベント）および経験CDFは、確率分布の変化の具体的な方向を記述する。同じ支持でTPDと符号付き周辺密度差を対応させる。Q20/Q80の区分は在来群から固定したイベントであり、連続TPDを区分した推定量ではない。両者の数値を直接同一視しない。
- TPDは8成分共通提案分布による数値積分、399回の地域ブロックbootstrap、固定ESSゲートと同一観察支持のreplay。積分誤差、有限標本に伴うTVの上方バイアス、区間の条件付き性を明示する。既存の二方向クラスタ区間は24個の観測イベント等に対するもので、TPD全体の二方向クラスタ検定ではない。TVの区間が0を含まないことを、分布同一性の棄却とは解釈しない。
- 低彩度型の減少、分散の変化、相対頻度曲線はすべて観測された確率分布の変化として解釈する。形質別選択勾配、環境に応じた生存・繁殖、母集団の真の形質頻度は別の推定対象。

### 図・報告の順序（新結果に依存しない固定構成）
Figure 4：従来の気候・形質hypervolumeと方向性共有率を維持し、既存のraw TPD重複を観察レベルの別指標として対応させる。
Figure 5：両種・全3形質について同一尺度のCore/Peripheral周辺密度と符号付き差を表示し、層別平均/統合TPD非類似度を比較する。連続CDFと固定周辺イベントの確率差で具体的方向を補足する。非積成分と固定感度はSIに集約。新TPDの数値・区間が未検証の間は数値パネルを作らない。実測結果が不確実な場合はそのまま示し、指標や支持を変更しない。既存の反証・測定監査の限界は残す。

Methods用英文（確率密度部分の草案、実行完了後に検証して使用）：
"Within each retained geographical stratum and climate class, we represented the three-dimensional distribution of photo-derived traits using a weighted Gaussian kernel density estimator on the species-specific native standardized scale (fixed bandwidth 0.5). We quantified TPD dissimilarity as total variation distance and distinguished the mean of within-stratum distances from the distance between equal-stratum mixtures, because local differences can cancel when pooled. To describe which aspects of the distribution changed, we examined signed marginal density differences and compared the joint distributions with products of their stratum-specific marginal densities. These descriptive decompositions concern the distribution of observed photographic phenotypes and do not identify natural selection or changes in genetic covariance. We retained the original hypervolume estimates and empirical probability contrasts and assessed conditional spatial-block uncertainty without selecting additional bandwidths, thresholds or significance tests."

mainおよび著者原稿は未変更。この追記はPR216内で管理し、実データ・数値検証が完了した場合のみ結果の記載へ移る。
