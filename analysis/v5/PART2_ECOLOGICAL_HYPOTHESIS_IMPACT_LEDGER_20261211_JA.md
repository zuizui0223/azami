# Part II 生態学的仮説・インパクトの証拠台帳
2026-12-11 JST。著者の洗い出し依頼。新規モデル・原データ再推定・原稿本文・図・Part I・main の変更なし。元のR3/R4ロックを変更しない。PR246の88候補PR変更パス監査および旧V4/V5、PR221/229/234/239/246/251–262の主要実測報告を照合した統合評価。全ファイル・全CSVの新規再監査ではない。元観察を共有する仕様は独立再現でない。現在の候補採用順位は編集上の判断であり事前登録でない。

CA=C. arvense、CV=C. vulgare。主要S2 161089観察、CA45875/40577、CV30560/44077（在来/移入）。写真C*、画像座標の向き、投影輪郭。形質型は在来q20/q80の3×3×3分類であり遺伝型ではない。

## A. ニッチ変化・ITV：主結果
A1 同一観察の3D密度overlap（PR218/229）：record CA annual .248017, monthly .504267, trait .954772; CV .380468/.496316/.937607。depth16 CA .219299/.436131/.547826、CV .269066/.351499/.537101。124移入地域すべてtrait>climate、在来にも同方向。原hypervolume方向性共有 .983080 CA/.815296 CV（別分母）。気候と形質の空間保守性の非対称。等価性・祖先形質不変を示さない。
A2 PR251/253/255/256：PC3調整trace比CV1.306–1.480、全27型×4で増加。CA .958–1.106（12–24型）；元5軸trace増加とは指標区別。両種全27×4でBIO15のq05低下/q95上昇、両尾確率増加。BIO15 variance比CA2.67–3.05、CV4.90–5.68。CV条件付き幅差+1.396〜2.145、TDWG3内-.586〜-.398、地域間+1.982〜2.543。raw地域内も正。CA/CVの生理耐性や人口学的成功の因果は未測定。
A3 PR256/261：CV BIO15 NN1.237092/IN1.226315/NI6.251551/II6.205536（第1添字形質頻度、第2形質別気候分布）。頻度成分-.483〜-.755%（純増比）、固定型の条件分布差が主要。PC3同様1.655〜3.557%相当負。数学的置換で因果寄与でない。CAL固定D1重み除外でも両尾増加。地域集計質量は北米優勢。
A4 PR246：同じ角度×輪郭文脈に標準化したCV高彩度群trace増加は低群より27.17–43.24%小さい。4仕様で高彩度頻度+5.8979–7.1195pp。相対増加=最も幅が広がる型という単純モデルに反例。27型の順位相関は重み依存。適応度・形質の機能的寄与を直接推定していない。
文献：Atwater et al.2018 doi:10.1038/s41559-017-0396-z; Häkkinen et al.2022 doi:10.1111/geb.13443; Cao Pinna et al.2025 PMID40748240。従来の種間ITV量→ニッチ動態の関連を、種内の形質別占有と頻度変化の区別へ発展させる。

## B. 形質頻度と変化方向：主結果
B1 PR234：201地域（CA40/50,CV37/74）、native LOO校正。低彩度頻度の余剰差CA -2.367/-2.689/-4.930pp、CV -3.532/-2.385/-3.378pp（record/observer/depth16）、固定大陸除外で両種負。CA depth16直接差-.75ppと区別。PR221 6複数block目的地で低彩度・高輪郭頻度の負符号が観察者両halfに共通。ただしlocal transfer不支持、独立導入でない。
B2 PR246 density bands：CV同一PC3共通気候密度の高彩度差 core50 +8.599–10.752、ring +6.900–7.667、outside +4.968–6.123pp。4仕様で順序一致。core+ringが正の帯内頻度成分の89.75–90.46%。outsideで低彩度も増加、中間減少。高彩度化が外側に限定されない。95%域外は真に未経験な気候と同義でない。高い密度floorではfull target輸送残差未確定。
B3 PR258：CV共通BIO15で連続平均差+.1252–.1606 native SD、低・中・高BIO15帯で高彩度頻度増加。固定native BIO15 conditional transport residual+7.885–8.593pp（4仕様）。PR255 regional annual PC3 record-only CV59/74正、北米48/57、平均+.207717 SD、その他+.040377（平均共有質量.04909）。北米気候重複度/記録数match22組でnative LOO超過+.186765、16/22正。正の形質水準差はBIO15だけでは再現しない。厳密五軸全域制御・気候独立性は未証明。
B4 PR184：旧146地理ペアの5気候方向すべて低彩度点差負(-5.94,-12.37,-9.83,-1.58,-9.40pp)、上側は混在。Holm3全不支持、直方向差支持不足。旧20.3→10.9%を現local R4（CA+.55pp、CV-5.33pp、two-way CI 0含む）と混同しない。異なる気候で似た下尾頻度変化という候補。
B5 PR261：CV BIO15低/高側の平均形質頻度方向ベクトル（3形質loglinear）cosine .9248/.8190、連続平均 .7822/.4804。近い気候方向の組の平均cosine .3550/.2233、反対方向 .1818/.0765。依存ペア・記述的、普遍収斂でない。
B6 PR246/257：共通BIO15連続差 CA angle+.0617–.0812 SD, outline-.0646–-.0486; CV chroma+.1252–.1606。CA Europe29/NA46 angle variance -.130571/-.119673（observer/record）写真・検出頭花数・月を合わせても中間角度+4.78pp observer、全75除外で方向維持。CV joint annual PC3/count mean+.1690–.1966 record。個体サイズ、カメラ重力方向、実際の性・発生段階は未調整、PR262 phenology annotation 0 usable。CA形態/ CV色という異なる主応答候補。
文献：Lozada-Gobilard et al.2026 doi:10.1002/ajb2.70186（Digitalisの形態頻度・適応度関係、単純な優位なし）。既存形質を保った頻度再編、ニッチ外のみの適応モデルの反証候補。遺伝的standing variationは未検証。

## C. 具体的な気候―形質方向：主結果接続と機構候補
C1 PR173/178：旧CV core外201/内938セル中央値697/897.5mm、BIO15 60.50/30.05、C*32.23/31.40。地理146ペアBIO12中央値差-36mm、平均+32.68mm；BIO15 median+3.45、mean+10.51（区間0含む）、乾季雨median-10.5mm。少雨・高BIO15に限定したcore外−内C*+5.24 Holm .052、厳しい三分位+6.05 Holm .015。旧事後的区分で他気候未調整。
C2 PR246 旧セル区分：CV移入の少雨内高−低BIO15 +2.40 C*、多雨内-2.42。4区分感度で方向同じ。最新実測161089の連続階層モデル（5設定、地理block、他軸・二次項）でCV BIO15勾配は627mm -.023934 [-.04015,-.00768]、966mm -.027007 [-.04241,-.01154]。支持25/25負、正負反転joint posterior .001667–.003067。CV彩度交互作用域間差+.00918 CrI0含む。旧正勾配仮説は採用しない。
C3 同上：CA彩度 BIO12×BIO15 native-.008946→intro+.010379、差+.019323 [.010233,.028310]。CV輪郭差-.014969 [-.027875,-.002021]。5設定すべて95%CrI方向維持。CA単純勾配の符号反転・種間交互作用・多重補正を主張しない。小さい条件付き関連。
C4 PR261：CV 74地域 signed5 BIO4 +.0840/.0833、点別CI正、全地域除外で正。native LOO -.09556/-.10672（直接域間差未確定）。NA57 BIO12+.1812/.1924, BIO4+.1708/.1629, BIO15+.0111/.0008。低BIO15高BIO4 30地域、全30高BIO12、chroma+.2526/.2130 SD、high+8.99/+7.73pp。全域で他3軸固定して+1SD BIO4/-1SD BIO15方向 +.1070/.1139、high+3.45/+3.53pp、点別区間正。BIO4×BIO15交互作用未確定。BIO12/BIO15 r=-.7124/-.6985。低季節性は少雨でない。旧PR246 recovered WLS CV移入BIO4+.197191/.174623、Holm5.64e-7/.0001293、nativeとの差Holm不支持。
C5 PR239：年間降水・撮影月降水偏差と彩度正、両種両重み。観察者 CA+.093910/+.134716、CV+.305436/+.160628（共通S1尺度）。CA季節降水直接域間差+.217664 [.108358,.326971]、record+.151699 [.019080,.284319]；CV直接差未確定。CV季節Tmax彩度+.449884/.517467 observer/record、直接差不確定。native-fixed 6軸気候平均移動 CV-.035233/-.043391 vs observed+.162971/.219426。同一関係の単純移植では説明不足、因果分解でない。
C6 PR166（旧V4異なる適格写真27200）：CV移入BIO05×RSDS彩度-.088454 CI[-.137027,-.039881] Holm .01146（標高あり）、-.085138 Holm .02409（なし）。日射傾きBIO05 z-1/+1で+.16661/+.06160。温度が日射―彩度対応を修飾する候補。元32件ごとの探索Holm、直接域間差なし。V5と混同しない。
C7 PR261 thermal：NA57 cold deficit +.15454/.15068、cold asymmetry +.19301/.20226（温度幅固定）、高温偏差は負・不確定。CHELSA寒冷係数はnear-photoを加えると減衰。WorldClim寒冷期係数残存程度異なる。実際の絶対低温・越冬死亡でない。地域変動と季節応答の区別が必要。
文献：Dalrymple et al.2020 doi:10.1111/nph.16737（339種の少雨・強光などと高い色彩対比）、Warren & Mackenzie2001 doi:10.1046/j.1469-8137.2001.00159.x（5種の水分処理と色型の繁殖成績交互作用）、Dellinger et al. doi:10.1002/ajb2.70044（色カテゴリー、寒冷/UV）、Lacey2026 doi:10.1002/ajb2.70106（温度・光・乾燥相互作用）。直接に支持されるのは多軸・環境依存の対応。単純な少雨高彩度普遍則は不支持。色素濃度・耐性の同定なし。

## D. 時間尺度・花の機能：補助結果（向きは独立して重要）
D1 PR239季節日射―角度 direct intro−native CA-.201818 [-.397231,-.006405]/-.321441 [-.479748,-.163135], CV-.278078 [-.491908,-.064249]/-.244872 [-.467234,-.022509]（observer/record）。全40/46 block deletion維持。両種・両重みで唯一の共通direct方向ゲート通過（27 contrasts）。個別群の符号確証とは異なる。画像角度であり雨天の運動/送粉機能未測定。外部実験 doi:10.1038/s41467-025-59337-6 はArabidopsis halleriの天候依存的な花の向きと誘引・保護を示す、アザミの運動の証明ではない。
D2 PR261 WorldClim pixel/calendar/year/observer FE：CV近時cold mean native-.179273/-.187117、intro-.199157/-.152839 record/observer、移入低彩度+.088934/.079802、高-.049650/-.037819。両域負対応。北米native温度応答の数学的移植でhigh増加+2.41/+2.64pp、実測+6.56/+4.86ppの37–54%相当（因果率でない）。他2軸を足すと重み感度あり。
D3 PR240 季節−年 Tmax low-tail probability derivative差 CA-4.26/-6.59、CV-8.74/-9.62pp（observer/record）。同じ符号だがCAとCVの季節単独応答は異なる。CV季節気候タイミングによるnative-intro頻度差は未確定。
D4 PR261 CRU matched：130960 primary、CV intro34661。observer FE strict実際の+1C middle+3.424565 [1.235358,5.613772]/+3.830795 [.721993,6.939598]pp。mean/direction未確定。matched normal mean+.021850/.019364 SD/C、anomaly-.008331/.006112; direct mean差不確定。middle anomaly-normal+1.709 [.022,3.396]/+3.094 [.650,5.537]pp；FEなし不確定。lead差middle+3.475/+5.208pp、coarse record区間0含む。短期の単純高彩度化を支持しない、安定化選択・温暖化と同一でない。
D5 PR246 fitted climate covariance audit CV target climate component variance native slopes fixed [.017280,.068405]/[.000753,.026812] < fitted intro .217160/.153026。native-fixed climate mean shiftも不足。推定係数の違いを反映する数学的境界、推定誤差伝播なし、真の感受性増加は未確証。

## E. 代替説明と独立証拠（Discussion/SI）
E1 PR259/260：BIO15単独・BIO15+RSDSおよび粗PC3輸送残差あり、精細5軸full targetの未支持質量を許すと0含む。粗5軸shared高彩度単独事象下限正だが高低方向はobserver不確定。PR224/227厳密支持CA2593/CV532、推論gate失敗。源環境だけでは不十分という限定的結論、気候独立性を主張しない。
E2 PR260：観測済み現代在来候補の任意混合で両種全域9周辺頻度を再現可能。CV16/74地域のhigh頻度が全候補上限を両full weightsで超える（depth16でも10/74、native LOO0/37）。有限創始/観測抽出/source cap slackに敏感。真の導入元・遺伝史・創始者効果を排除できない。
E3 PR260：固定BIO15輸送と実測highの差に必要な相対開花観察倍率CV1.528–1.647。独立de Jong 1989 CVロゼットサイズによる開花12/85 vs63/95、RR4.697。色特異的でない。仮想サイズモデルは二分類不十分・六分類で可能、強い相関を要する。PR262実測annotationなし。選択過程/開花選別の区別は独立データ必要。
E4 PR246 external bridge：Warren実験のC. palustreの有色/白色推定種子数比 給水.8542、乾燥1.8842、比の比2.2058。両型とも絶対種子数低下。Mogford1974白色型への選好（doi:10.1038/hdy.1974.91）。別種実験、色素の有無と連続写真C*は異なる。soft-selectionモデルは仮定下の両型維持可能性であって focal 推定でない。CA近雌雄異株で雌雄頭花の形態・開花後変化（Tiley2010 doi:10.1111/j.1365-2745.2010.01678.x）。CV花芽形成/春化の個体群差（doi:10.1111/j.1600-0587.1994.tb00103.x）。測定と機構検証に生物学的根拠。
E5 PR229/236/246：地域と月の変異が期間差より主要、2018–21/2022–25 CV期間成分頑健でない。移入年代は同定不可。一般的な形質共変動/収斂・局所transfer・予測改善は一様でない。SDMの予測精度改善や不支持を生態機構の証明としない。

## 採用の優先順位
主軸 R3=A1/A2/A3、R4=B1/B2/B3/A4、接続=C3/C4/C5/D1。C1/C2の旧と最新の相違を反証の必須文脈として保持、C6/C7/D2–5は気候応答の時間・条件依存性の補助、Eは限界と次の独立仮説。特にD1は共通直接差なので単なる彩度の補足として埋没させない。CA固有の角度・輪郭の結果も保持する。仮説の検定・係数の不確実性・記述的方向の3段階を区別。大きなメッセージ：形質レパートリーの広い気候占有とその頻度再編は異なる気候軸・スケールに対応し、最も拡大する形質型と最も濃縮される形質型が一致しない。全球植物一般の法則や初の発見とは断定しない。
原稿本文や固定主図は未変更。今後の追加は独立した性/段階/色素/同一個体/適応度・由来情報、または独立種による一般性検証を優先。新しい気候変数/lag/閾値探索を優先しない。

## 固定参照
[旧R3/R4](https://github.com/zuizui0223/azami/blob/55463f8319bd42ab646a9d0b9d004b1fd545d1de/manuscripts/v5_two_part_20261126/V143_R3_R4_REPORTING_LOCK_20261210_JA.md)
[PR246全PR監査](https://github.com/zuizui0223/azami/blob/8e9ef6392ecc9cecab101f40b88fa05a109cd3e6/docs/JTNM_PART2_ALL_PR_FILE_AND_RESULT_AUDIT_20261211.md)
[PR246雨階層](https://github.com/zuizui0223/azami/blob/8e9ef6392ecc9cecab101f40b88fa05a109cd3e6/docs/JTNM_PART2_RAIN_HIERARCHICAL_EMPIRICAL_RESULTS_20261211.md)
[PR246密度帯](https://github.com/zuizui0223/azami/blob/8e9ef6392ecc9cecab101f40b88fa05a109cd3e6/docs/JTNM_PART2_NATIVE_DENSITY_BANDS_RESULTS_20261211.md)
[PR246形質別気候幅](https://github.com/zuizui0223/azami/blob/8e9ef6392ecc9cecab101f40b88fa05a109cd3e6/docs/JTNM_PART2_BREADTH_FREQUENCY_RESULTS_20261211.md)
[PR261方向](https://github.com/zuizui0223/azami/blob/9d1b7cca79a632829662d49c9b26ace1ad9e6ec3/analysis/v5/PART2_JOINT_BIO4_BIO15_CHROMA_RESULTS_20261211.md)
[PR261年次](https://github.com/zuizui0223/azami/blob/2738321fa003c372c60b8dffb4f682b464b2fcee/analysis/v5/PART2_MATCHED_NORMAL_ANOMALY_RESULTS_20261211.md)
[PR239季節差](https://github.com/zuizui0223/azami/blob/bb875f9072ab3a50daa0c211b7f773543d38217d/analysis/v5/PART2_SEASONAL_EFFECT_INFERENCE_RESULTS_20261210.md)
[PR166温度日射](https://github.com/zuizui0223/azami/blob/f28b0727dc8401a5d81aef8ef83734fcd6ac2deb/analysis/v4/results/20261031_S1_S2_BIO05_RSDS_INTERACTION_SOURCE_VERIFIED_JA.md)
