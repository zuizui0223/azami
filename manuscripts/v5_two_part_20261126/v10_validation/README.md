# アザミ論文 V10　解析記録（2026年11月29日）

先に統合PDFを参照。主図5aが示す正の曲率は、33地域のどれを除いても同じ方向だったが、地域を単位にした不確実性の取り方により支持が変わった。図5bの主定義では、元の写真測定値の高彩度側が低彩度側に比べて相対的に多い。花冠だけの色分布とみなせる範囲は、無作為に選んだ元写真の監査で限定された。

## 原稿構成

英文本文、図注、補足説明は編集可能。表計算ファイルにはアーカイブの数表と今回の追加表の両方が入っている。主図1–5と補図S1–S5の各PDFがV10の最終作図版。S1は比較用に以前の分散推定を使った図を保存しており、図5aの新しい感度区間は主図5と追加表に示す。主図4の点群は、実際の測定から推定した三次元集合を表すシミュレーション点。個々の頭花の観察点とは単位が異なる。

## 検証結果

1. 新規気候にある画像由来の三形質空間のうち、在来域と重なる割合は C. arvense 98.3%、C. vulgare 81.5%。セル数を揃えた8反復でも72.3–88.2%、63.5–75.7%。気候のPCA-env密度面を2種とも再現。形質空間の割合は確定したR出力を参照。
2. C. vulgare の図5aを338対・9,825観察で再適合。二次係数 +0.1417、元のHolm P=0.00284、20°地域除外による感度分析では95%区間 −0.0122～+0.2956、Holm P=0.748。帰無仮説は12係数で補正。図5bは146対・4,259観察。元の95%気候コア定義で二次係数 −0.1655（Holm-24 P=0.0264）。在来域の彩度第90対第10百分位で、推定された新規／類似の相対密度比の比は3.02（点別95%区間 1.50–6.10）。代替定義は1.40（0.72–2.74）。第95対第90百分位での主定義の比は0.96（0.78–1.17）。
3. 4群×3彩度層から各1観察を無作為抽出。24枚・56頭花の写真入力から元の演算値を再現。比較群・元値を伏せて花冠内に2か所を指定できたのは24頭花。全頭花を判読できた観察は1、一部は9、すべて判読不能は2。ROIと元値の頭花別差の中央値は+7.34 C*。この層化標本で観測した件数と差は、全記録の誤測定率や補正量を示さない。黄色系マスク画素が過半数の頭花を除くと二次係数は図5a +0.1901（312対）、図5b −0.1288（125対）。感度分析の符号が残っても花冠だけで再解析したことにはならない。
4. 図1の地図を元の記録から構築し、両パネルとも5°セル内5記録以上を表示。在来域237セルの件数は公開済みの独立した集計とすべて一致。図S4の掲載写真4枚は各写真ページでCC BY 4.0を確認した。原稿は著者確認段階。花冠自体の色に結論を広げるには、同一画像を複数の専門家が評価できる拡大標本と、蕾・冠毛・不明瞭な画像の処理規約が必要。

## Reproduction and files

The prior analysis commit is 4f8c898a83b2166cef36b3fd310c1c62f2b88047 (zuizui0223/azami). The original figure archive SHA-256 is d847e8d595e850ef15bae6afc39ea2fe0a88a3c94f844b6464a40f594ff6e3c5. Independently restored inputs include the 406,582-row original measurement table (SHA-256 b49a093c849928c456d6747ec51772b5a6b78debb2ae5eb5dbe2a91b08f66dd7), WCVP authority, the photo roster and the five CHELSA rasters. The observation-level data and cropped source images remain in the controlled working data. Aggregate outputs in this directory contain the necessary values to render revised charts. Numerical mask replay verifies the values on redownloaded image files: the historical source JPEG hashes were not available.

- For Figure 1, see figure1_reproduction.md and render_figure1.py.
- For Figure 5, plot_figure5.py accepts the block-jackknife curve CSV, the original novel-climate curves CSV, and the output stem. The pointwise intervals are sensitivity intervals in panel a and the original clustered intervals in panel b. Use run_fig5_jackknife.py with the frozen analysis repository on PYTHONPATH to refit from the private source records. The equal-block endpoint deletion is a sensitivity analysis under unequal region sizes.
- For Figure S5, plot_figure_s5.py uses aggregate input only. figure5_pilot_methods.md documents blinded image scoring. The colour-flag sensitivity uses all original matched observations and reports the effect of changing the included observations separately from reaggregation within them.
