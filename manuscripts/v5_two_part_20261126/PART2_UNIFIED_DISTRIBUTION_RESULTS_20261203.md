# Part II — 統一分布検定の結果と原稿への反映 (2026-12-03)

**判定：144/144検定完了。Holm補正後の支持0件。V14.3の多変量形質空間の主結果を維持し、単変量の頻度・分布幅変化は統一探索解析の候補として提示する。** 彩度のみを選んだ先行検定の補正範囲と今回の全形質の補正範囲を併記し、狭い検定族へ事後的に戻さない。

## 1. 検証記録

- [固定設計](PART2_UNIFIED_DISTRIBUTION_DESIGN_20261203.md)・[実装](../../analysis/v5/v143_part2_unified_distribution.py)・[集計監査](../../analysis/v5/v143_part2_unified_audit.py)。
- 初回 [46998264436](https://github.com/zuizui0223/azami/actions/runs/46998264436) は合成テストのゼロ差に対する許容誤差不足で停止。数値許容誤差のみ修正。
- [成功run 46998432010](https://github.com/zuizui0223/azami/actions/runs/46998432010)、commit `7e22164db1888f05705a9d1e31f8fe0df105ac0f`、job 143884096538。artifact 15668372209、373120 bytes、SHA256 `f2048affd49cfced2bbd05cd2332ccef58f2233b1d68621ea447887f74e61f18`。ZIP実体でハッシュとCRC確認済み。
- 出力：tests 144行、summary 96行、CDF 19,296行、legacy 4行、median audit 18行、receipt。ローカルでHolm36/72/144を再計算（最大誤差5.56e-17 / 0 / 0）、各キーの重複なし、CDF単調性、確率範囲、標準化座標、幅・両端頻度の恒等式、同じセル集合、全120スカラー検定の群集計値との照合を確認。分位点境界の不一致0件。これは集計からの独立照合であり、非公開元データの独立再推定ではない。
- 1°セル中央値の再計算は在来・移入全域で旧中央値と一致。新規性が分類された移入セルでは、7形質×セルの項目に差がある（CA chroma 1/angle 1/outline 2、CV 各1）。新方式は残ったセルに属する全適格観察の中央値、旧方式は気候分類済み記録の中央値など集計順が異なる。マッチセル集合は固定。両者を同じ値とは仮定しない。

## 2. 検定族の全体結果

| 表現 | 検定数 | raw P < .05 | Holm72 < .05 | 最小raw P | 最小Holm72 |
| --- | ---: | ---: | ---: | ---: | ---: |
| 観察記録・等セル重み（主） | 72 | 7 | 0 | .00341797 | .24609375 |
| 同じ観察のセル中央値（感度） | 72 | 6 | 0 | .01098633 | .791015625 |
| 全体 | 144 | 13 | 0 | .00341797 | — |

全144 Holmの最小値 .4921875、固定比較別Holm36の最小値 .123046875。いずれの指定した補正範囲でも新しい支持なし。非有意は同等性や形質の不変の証明ではない。以下の表は探索的な効果量と不確実性の記述であり、事後的な部分検定族の採用ではない。

## 3. 各比較の主解析（等セル観察重み）

| 種・形質 | 比較・指標 | 基準 → 比較 | 差 [点別95%区間] | raw P | Holm72 |
| --- | --- | --- | --- | ---: | ---: |
| CA 彩度 | 在来→移入・中央80%幅 | 19.5012→21.2479 C* | +1.7467 [−3.8337,4.6338] | .3495 | 1 |
| CV 彩度 | 在来→移入・中央80%幅 | 34.5030→39.4959 C* | +4.9929 [.9007,9.9949] | .0375 | 1 |
| CV 彩度 | 在来→移入・SD | 13.2595→15.0115 C* | +1.7519 [.5653,2.9887] | .0130 | .8970 |
| CA 彩度 | 類似→新規・最低五分位 | .184361→.113461 | −.070901 [−.266123,−.017429] | .0234375 | 1 |
| CV 彩度 | 類似→新規・最低五分位 | .203125→.108681 | −.094444 [−.132977,−.030433] | .00341797 | .24609375 |
| CV 彩度 | 類似→新規・最高五分位 | .233572→.269756 | +.03618 [−.06600,.08865] | .67993 | 1 |
| CV 彩度 | 類似→新規・中央80%幅 | 39.7488→38.1974 C* | −1.5514 [−5.4493,1.6441] | .31006 | 1 |
| CV 向き | 在来→移入・平均 | 64.6304→67.0582° | +2.4277 [−2.5877,9.0007] | .3485 | 1 |
| CV 向き | 在来→移入・SD | 38.6330→39.8579° | +1.2249 [−4.0099,6.0309] | .6195 | 1 |
| CV 向き | 類似→新規・平均 | 63.9162→66.3282° | +2.4121 [−.5884,10.7337] | .22656 | 1 |
| CV 向き | 類似→新規・SD | 37.3890→41.2845° | +3.8955 [2.1617,7.7851] | .00341797 | .24609375 |
| CV 向き | 類似→新規・中央80%幅 | 97.1385→113.9259° | +16.7874 [4.0840,36.1419] | .01318359 | .8970 |
| CV 向き | 類似→新規・最低五分位 | .18522→.23178 | +.04656 [−.00699,.09241] | .15234 | 1 |
| CV 向き | 類似→新規・最高五分位 | .185901→.214661 | +.028760 [.009752,.081840] | .00805664 | .56396484 |

CA = Cirsium arvense, CV = Cirsium vulgare. 域間は気候マッチ457/338対、移入域内は地理マッチ30/146対。全て輪郭を含む共通3形質適格観察。C*は画像彩度、角度は画像の垂直軸基準。区間は同時区間ではない。CVの新規角度SD増加はセル中央値でも23.90884→29.01199° (+21.34%; raw P=.01098633, Holm72=.791015625)。以前の角度検定（23.909→29.009°）とのごく小さい差は上記の中央値集計仕様による。両種・両比較・両表現で輪郭のraw P<.05はなし。全CDF距離検定はHolm補正後不支持。CDF距離の正の区間は非負距離の標本分布であり、差の有意性と解釈しない。

**生態的候補。** CVでは、域間の彩度幅増加と移入域内の低彩度頻度低下は別の現象。新規気候で彩度分布が広がったとはいえない。向きについては、域間の中心・SD差の支持がなく、移入域内でのみ分布幅・SDの増加候補が揃う。角度の上位五分位の増加候補もあるが、下位五分位の増加・両端の同時増加・形質間の変化量の差は確証されていない。CAの角度の方向的平均差候補や分布縮小候補も含め、全検定を保持する。統計的に有意な形質間差を直接検定した結果ではない。

## 4. 旧V14.3との対応

| 旧エンドポイント | 再現値 | 旧推論（凍結済み） |
| --- | --- | --- |
| CA 域間彩度幅 | 19.501175→21.247900 | 97.5%区間は0を含む |
| CV 域間彩度幅 | 34.502965→39.495894 | +14.47%; 97.5%区間 [.115,10.981] |
| CA 新規気候の低彩度頻度（在来共同支持内） | .184361→.113461 | Holm2=.0234375 |
| CV 新規気候の低彩度頻度（在来共同支持内） | .202579→.108681 | Holm2=.0068359375 |

旧4点推定および低彩度の旧2 raw Pの再現ゲート通過。今回の新しい低彩度頻度は在来共同支持による切り詰めなし（CV基準2190記録、旧2188記録；比較2071記録は同じ）。効果はほぼ不変。新しい推論はseed・範囲・補正族が異なり、旧の点別/97.5%区間の扱いと新しい近似P値を混同しない。旧結果は探索的な焦点比較として明示的に残すが、全形質の統一主判定より強い一般化に用いない。

## 5. 原稿の改訂方針

Result 3: **Climatic occupancy and sharing of native phenotype space** — 原型のGaussian hypervolumeと区間、共有率はそのまま。集合の重複は確率密度の同一性ではない。

Result 4: **Marginal distributions across ranges and climatic contexts** — まず全形質を同一枠組みで検定し、多重補正後の支持がないことを本文に明記。その後、旧焦点比較の彩度頻度・幅結果と新しい向きの分布幅候補を、事後探索の効果量・区間とともに簡潔に提示。新規気候で分布の維持・再配分が証明された、形質別の異なる選択、遺伝的な既存変異の利用などとは結論しない。

Suggested Results text:

"Marginal comparisons used the same two cell-matching designs and distributional endpoints for chroma, image-referenced angle and projected outline in both species. None of the 72 observation-weighted tests or 72 cell-median sensitivity tests remained supported after Holm adjustment within representation. Nevertheless, the targeted low-chroma contrasts were numerically reproduced. In C. vulgare, the fraction of observations below the native lower quintile was 20.31% in analogous and 10.87% in novel climates (unadjusted P = 0.0034; Holm-72 P = 0.246). Orientation differed little between climate-matched native and introduced cells, but its standard deviation in geographically matched introduced cells increased from 37.39° to 41.28° in novel climates (unadjusted P = 0.0034; Holm-72 P = 0.246). The corresponding cell-median estimate increased from 23.91° to 29.01°. These exploratory patterns motivate direct measurements of the processes determining phenotype frequencies but do not establish general changes in marginal distributions."

The new aggregate CDFs at 201 native-standardized grid points are descriptive displays. The test's maximum CDF difference was evaluated at exact pooled observed knots in the protected runner; the grid is not a reconstruction of those observations. Keep the full downloaded aggregate ZIP, including all negative tests, with the author records. The Actions artifact is time-limited. No protected source data or new manuscript binary released.

**Status:** code, fixed design, successful run and reviewed aggregate results recorded in draft PR #178; current main manuscript not replaced. This is a proposed scientific revision, not an approved submission.
