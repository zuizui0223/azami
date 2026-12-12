# 全球BIO4直接検定と採用範囲 — 2026-12-12 JST
固定設計 b0c057c2、コード c7128010、実行 [48780625996](https://github.com/zuizui0223/azami/actions/runs/48780625996) (736c8cc7)、job149967782764 SUCCESS。実物artifact16521421582 SHA256 697ba9cfd75b8588fda0bc57c66e9556a363e48ec2bc161b76d7b3789a2ab6f8、前段16497445936 SHA256 14f11ab12dbd3a71f9404bcdf359b016dc36a2ecdf5c3ef42d10846dd9e11f1b、全20 CRCを現runtimeで確認。元161089観察（CA45875/40577、CV30560/44077）、地域適格74・北米限定なし。96/96 fit complete、1152係数、576直接差、32元モデル再現、8 D1行。独立集計検算で384 pooled BIO4係数、全直接差・区間/p値/Holm24・カテゴリ係数和・支持件数・D1再現、最大誤差2.144e-13。元実行の6係数再現最大8.438e-15、FE最大直交誤差1.764e-10。個票からの独立再推定でない。
## CV: 全球と局所の勾配
普通の全球共通利用可能性調整4仕様（2背景×2重み、他4気候軸調整）。平均彩度/native SD per BIO4 native SD:
| モデル | 在来域 | 移入域 | 移入−在来 | 正の点別区間 | Holm24通過 |
|---|---:|---:|---:|---:|---:|
| pooled | -.100162〜-.052317 | +.099725〜+.112615 | +.152042〜+.212717 |4/4|4/4|
| 5°地理・年月FE | -.227734〜-.168856 | -.054005〜-.043816 | +.124198〜+.178378 |4/4|2/4|
| 地理・年月・観察者FE | -.090409〜-.019163 | -.169090〜-.115290 | -.149928〜-.024881 |0/4|0/4|

200km背景二方向クラスタ点別95%区間：記録 pooled+.212679 [.129027,.296331]、geo_calendar+.127883 [.043375,.212390]、strict-.024881 [-.151024,.101262]。観察者重み pooled+.152042 [.076859,.227225]、geo_calendar+.178378 [.078816,.277940]、strict-.141628 [-.333064,.049808]。strict CV移入平均勾配はraw/adjusted全8仕様で点別区間が負、係数-.169090〜-.109344。調整4仕様の高彩度頻度勾配-.033046〜-.022600、全区間0含む。直接差は平均・高彩度頻度とも調整4仕様すべて負の点推定、全区間0含む。pooled高彩度頻度差+3.738〜6.487pp/native climate SD（Holm2/4）、低彩度頻度差-5.536〜-4.958pp（Holm4/4）。geo/calendarを入れると平均は両域負、在来側の負勾配が強い。正の局所高彩度化や域間反転を採用しない。
## 他形質と支持制約
CA strict FE平均彩度直接差+.149324〜+.190631（共通利用可能性調整4仕様、点別95%区間4/4正、Holm0/4）。CA在来平均勾配負、移入は符号混在・全4不確実。strict FEの全192直接差中Holm通過はCA中間角度full_WCVP observer common_availabilityの1件（+.140499 [.055519,.225480], Holm .045908）のみ、仕様間で再現せず主張に昇格しない。rawの背景2仕様は同じ解析で独立反復ではない。
CV strict FE計算の残存行は在来20828/30560、移入23712/44076（調整1行重み0）。反復singleton除去の残りは数学的に残差0。残存行数は独立観察数や自由度ではない。全観察を元データに使用しても全観察が局所勾配の識別に寄与しない。固定効果による変化を観察者バイアスのみと解釈しない。広域の生物学的差も除き得る。気候季節性を実際の寒冷ストレスや適応度と同一視しない。区間は固定重み・モデル条件付き、全探索の確証的検定でない。
## Part IIへの採用
1. CV共通形質重みBIO4条件付き分散比1.398〜1.755、26〜27/27型増加。CA .638〜.767、0〜1/27。最大5変数分散増加固有ベクトルBIO15平方荷重.783〜.802、BIO4 .101〜.125。符号付き歴史的移動でない。
2. CV低BIO4尾部約5%→9.50〜11.24%、全4通常調整で増加。高尾部は記録0.74〜2.12%、観察者15.00〜19.17%、平均BIO4+.257〜+.558 SD、中央値も上昇。低尾拡大を全体の低方向移動と混同しない。
3. CV高彩度型頻度増加+5.898〜7.119pp、BIO4帯の構成置換成分-.183〜-.102pp、帯内頻度成分+6.081〜7.221pp。連続native BIO4条件頻度固定移植残差+6.616〜7.874pp（未支持質量境界、CIでない）。大陸等重みでも頻度差・残差正、しかし平均彩度差負、高BIO4帯で最大という順位は維持されない。
4. BIO4総分散の四混合分解：通常頻度成分-.006816〜-.006545、条件付き気候成分+.345801〜+.512586。大陸等重みの頻度成分+.086532〜+.119367に反転するが、条件付き成分+.869714〜+1.155707が大きい。分布の数学的分解で因果的貢献・必要条件でない。
5. 全球BIO4平均彩度の直接域間差は支持、局所・観察者内の差は不支持。異なるスケールの対応として保持する。気候占有と形質頻度再編の非同調が中心、自然選択の方向は未測定。

R3＝共有される表現型レパートリーと気候幅の変化。R4＝形質頻度再編と気候占有の非同調を条件付き分布・相互置換で提示。BIO4の全球正・局所負を両方図示候補にする。厳密5軸全域支持不足、由来、発生・観察条件未識別を開示。固定設計通りこのBIO4直接検定で追加探索を終了する。原稿、Part I、main、元推定式は変更しない。編集上の採用提案であって原稿凍結変更ではない。

Candidate English results: For C. vulgare, the increased occupation of low-temperature-seasonality conditions co-occurred with enrichment of high-chroma observations. Changes in the marginal distribution of temperature seasonality did not reproduce that enrichment under the contemporary native conditional frequency function. Although the pooled partial association between temperature seasonality and mean chroma differed between ranges, the positive association in the introduced range did not persist after geographic and calendar fixed effects. With additional observer fixed effects, the introduced-range association was negative and the direct range contrast was unresolved. These results distinguish climatic occupancy from floral frequency redistribution without identifying selection or adaptation.

Reproducibility: actual local audit.py SHA256 95721e4ca3d2d0c4e3bdb5b7f32ec65d90f9b8c0131c1c82ef427c782d14a40c; detailed RESULTS_JA.md fdeb1579b0d364daacde7b0873c81431caa2fd43c6d7521ee84fb2cfa290eaba; companion azami_global_bio4_direct_verified.zip SHA256 ffe14adf6950a8fbef8bb98ca87fe70f333527e531a6d05bb59a463a677e2811,15 CRC-verified members, actual executed script and all tables supplied in chat. Source ZIPs separate. No new raw-source execution or access change in this audit.
