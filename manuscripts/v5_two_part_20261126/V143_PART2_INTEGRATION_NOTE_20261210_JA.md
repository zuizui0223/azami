# Part II 統合判断と証拠台帳 — 2026-12-10 JST

**更新：** [R3・R4最終報告仕様](V143_R3_R4_REPORTING_LOCK_20261210_JA.md) で本文・図4/5・補遺の採用を固定した。以下の候補表現は判断の履歴と固定出典として保持し、最新の図構成は新しいロックを優先する。

## 採用提案（著者レビュー用、既存方法ロックは変更しない）

中心問題：**種が占有する気候空間の違いは、その種内の表現型空間の違いをどの程度伴うか。** 「なぜ侵入に成功したか」ではなく、現存する気候分布と表現型分布の非対称性を比較する。

R3の旧方向性共有率とR4の固定局所推定対象はそのまま残す。PR218 A/Bの完了済み結果はR3を補強する候補（新たなR5にはしない）。PR225–228、PR223/224は解釈・反証を支える。すべて同じ161089観察を広く共有する解析で、独立メタ解析や独立生物学的追試ではない。原稿の探索後の採否判断であり事前登録ではない。

## 主要な証拠と主張の上限

| 役割 | 固定結果 | 言えること / 言えないこと |
|---|---|---|
| Part I R1 | 242分類群、157822観察、種内形質分散70.5%（66.6–74.2%）；29,161種対の気候対応β=.0372、78種の局所対応未確証 | 種平均だけでは観測形質多様性を記述できない。系統・適応・階層差の証明ではない |
| Part I R2 | 降水季節性―彩度係数+.206/+.226、Holm30は全不支持 | 個別形質の探索的環境関連。Part IIの彩度変化の原因ではない |
| R3 原解析 | 在来core95外の形質HDR方向性共有 CA .983080/CV .815296；観察TPD .950650/.956007 | 現存在来形質範囲の共有。体積と密度を同一視しない。祖先・新規遺伝変異の同定なし |
| R3 A | 同一観察・同じ3D、全域の年気候/撮影月周辺/表現型 overlap CA .248017/.504267/.954772、CV .380468/.496316/.937607。等観察者深度で124移入地域すべて同方向、在来対照にも同傾向 | 気候の違いに対して形質共有が大きい。侵入による発生・背景補正ニッチ・形式的次元間検定ではない |
| R3 B | 全観察連続近傍、年間気候の within >99%、撮影月周辺95.07–98.73%；12/12全域気候trace差の98.4%以上がwithin成分 | 分布の算術的構成。個体の許容幅、ニッチ体積の拡張、機能的冗長性、侵入の原因ではない |
| R4 固定 | CV Stability低彩度 -.053298；two-way [-.122939,.016342]、CA +.005506不確実。局所TV CA .250141/CV .330697、統合 .103418/.098304 | 分布共有と局所確率差は両立。TVの不等式は凸性、有限標本バイアスもある。選択・種差・一様な頻度変化の証明なし |

## なぜ新しい主張を強めすぎないか

- PR225のSDM：在来モデルは移入域の空間ブロック内で面積基準より良い相対記録強度を予測（CA +.455922/CV +.335340、両条件付き区間正）。絶対分布/定着率予測ではない。形質マークとの積の周辺は同じSDMであり、形質を追加して種分布が改善したわけではない。
- PR225/226：年気候から形質への条件付き予測は正規分布・KDEとも不支持。KDE移入支持8,827/7,866。在来内でも不支持、局所ドナーの小標本・平滑化も影響し得る。侵入による関係喪失や無影響の証明ではない。
- PR218 B/PR223：CV撮影月周辺条件に予測情報あり。Bの形質→気候の同一範囲内holdout MSE改善（CV移入2.51%/1.93%）とPR223の気候→頻度log loss改善は別の推定対象。PR223では全域頻度差の再現改善なし。開花時の実測曝露や日付の効果と分離できない。
- PR224/227：気候構成の調整のための支持不足。今回PR224の元runを回収・独立集計監査。CA2593/CV532（全形質記録の3.00/0.71%）、5/6と4/6 fold-half、両種推論不可。PR227はCA162のみバランス失敗、CV0。気候非依存の分化を確認したとは書かない。
- PR228：地理ブロック対固定の距離縮小率8主比較すべて区間に0。八つのソフト参照点のwithin97.4–99.5%、ブロック独立基準超過0.13–0.72 pp。条件付きHDRは体積比89.4–97.1%（CA移入は参照点質量41%のみ）。Bと同方向の記述的感度。等価性は未検定。
- PR218地域モジュール・生物相・隔離：地域重複は高く、CAの全分散低下は地理平均の違いの縮小に偏るが、CVや半球間で一様でない。生物相の潜在分布によるドナー重み付けは一般化した改善なし。直接境界比較支持不足。交雑・創始者効果・送粉選択・収斂の機構は未同定。
- PR215測定：既存選択条件内でのchroma-only感度は歴史的CV低頻度差の負方向を保つが、任意欠測の符号は未同定。独立した同一頭花の真の色・重力基準角度・形状・性/開花段階ラベルは不足。撮影誤差による関連減衰を除外しない。

## 図と原稿の役割分担

Figure 4：原R hypervolumeと方向性共有率を残し、同一次元・全観察の非条件付き重複比較を追加候補とする。Bの気候分散分解は本文の主要数値として提案（必要なら図4の補助パネル）。図番号・元推定対象を増やさずR3の範囲内に置く。Figure 5：固定R4の全3形質周辺密度/CDFと局所・統合TPD、低彩度の不確実性。原図を勝手に変更しない。補遺：全SDM、共通支持失敗、地理参照点、撮影月予測、地域/隔離/生物相、測定監査。

タイトル候補（新規提案、著者未承認）: **Broad sharing of floral phenotype space across climatic displacement in thistles**. 本文の統合結論：Observed floral phenotype distributions can remain broadly shared across distinct climatic distributions, with greater observed climatic variance concentrated within rather than between continuous phenotype neighborhoods. ただし同じ条件での繁殖・生存を測定していないため、機能的冗長性をタイトルや確定結論にしない。

## 正確な出典（固定commit）

1. [Part I 統合 R1/R2、PR217](https://github.com/zuizui0223/azami/blob/1d033be6433087f351a61abba470b4ad5b42d1cb/manuscripts/v5_two_part_20261126/V143_PART1_INTEGRATED_TEXT_20261209.md)
2. [PR216 Part II 方法ロック](https://github.com/zuizui0223/azami/blob/fcc5d8fbebdf65fb8d15b72d1f5e7fab65afb1e9/analysis/v5/PART2_FINAL_METHOD_LOCK_20261209_JA.md)、[地域R4](https://github.com/zuizui0223/azami/blob/fcc5d8fbebdf65fb8d15b72d1f5e7fab65afb1e9/analysis/v5/PART2_REGIONAL_R4_OBSERVATION_RESULTS_20261209.md)、[連続TPD](https://github.com/zuizui0223/azami/blob/fcc5d8fbebdf65fb8d15b72d1f5e7fab65afb1e9/analysis/v5/PART2_REGIONAL_TPD_RESULTS_20261209.md)
3. [PR218 A 非条件付きoccupancy](https://github.com/zuizui0223/azami/blob/a3a3128bfbe4164d7918472f1b1e6ea8de839310/analysis/v5/PART2_UNCONDITIONED_NICHE_PHENOTYPE_RESULTS_20261210.md)、[B 連続形質条件付き気候分解](https://github.com/zuizui0223/azami/blob/a3a3128bfbe4164d7918472f1b1e6ea8de839310/analysis/v5/PART2_PHENOTYPE_CONDITIONED_CLIMATE_RESULTS_20261210.md)、[地域モジュール・隔離](https://github.com/zuizui0223/azami/blob/a3a3128bfbe4164d7918472f1b1e6ea8de839310/analysis/v5/PART2_REGIONAL_MODULES_ISOLATION_RESULTS_20261210.md)
4. [PR223 頻度・撮影月気候](https://github.com/zuizui0223/azami/blob/a20ed7b80d661b04a56a4c0e0ac2e8e8e72b6351/analysis/v5/PART2_FREQUENCY_FIELD_DRIVERS_RESULTS_20261210.md)、[PR224 今回の原artifact監査](../../analysis/v5/PART2_FREQUENCY_COMPOSITION_DECOMPOSITION_RESULTS_20261210.md)
5. [PR225 SDM](https://github.com/zuizui0223/azami/blob/e40db40007525d3736de13519f8f9a964f8d5c3e/analysis/v5/PART2_CONTINUOUS_MARKED_SDM_HYPERVOLUME_RESULTS_20261210.md)、[PR226 KDE](https://github.com/zuizui0223/azami/blob/11580dc0a83aed6240dc3a65b16efe34ce12f931/analysis/v5/PART2_EMPIRICAL_MARKED_SDM_SENSITIVITY_RESULTS_20261210.md)、[PR227 共通気候](https://github.com/zuizui0223/azami/blob/d721f6eb752310f0465e68d02ca3e6eeff5ac069/analysis/v5/PART2_SHARED_CLIMATE_CONTINUOUS_DISTRIBUTIONS_RESULTS_20261210.md)、[PR228 ニッチ分解](https://github.com/zuizui0223/azami/blob/e40db40007525d3736de13519f8f9a964f8d5c3e/analysis/v5/PART2_CONTINUOUS_PHENOTYPE_NICHE_PARTITION_RESULTS_20261210.md)
6. [PR215 eligibilityとchroma-only感度](https://github.com/zuizui0223/azami/pull/215)、[PR218 機構・測定audit進捗](https://github.com/zuizui0223/azami/pull/218)

新しい独立優先事項はPR218で着手済みの測定監査の実施可能性確認・ブラインド人手検証。今回そのラベルを生成したわけではない。気候予測や共通支持を有意な結果が出るまで再探索しない。統合稿はPR228から別ブランチに追加した編集案であり、PR218/216/217のブランチをmergeしていない。元の主解析、画像、図、main、author-only Word/補遺は未変更。
