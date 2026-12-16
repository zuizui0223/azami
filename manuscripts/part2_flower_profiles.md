# 花型ごとの占有気候
Part IIの記述資料。Part IのR1と同じ密度推定ではない。R1の分類群間比較は在来157,822観察、242分類群の3形質と5気候変数をそれぞれ連続分布化した。R2は分類群×地域格子の中央値を使い、分類群平均の差を除いた偏関連を求めた。前稿の「分類群間の正の彩度勾配」という記述は撤回する。R1の分類群間類似とR2の方向性は別の推定対象である。

## Occupied climates of floral states
We assigned all 161,089 eligible observations to combinations of corolla chroma, image-referenced capitulum angle and projected outline aspect ratio using species-specific native 20th and 80th percentiles. We retained every observation, including repeated records at the same location. We summarized the distributions of WorldClim 2.1 values at the recorded coordinates separately by state and range. No geographic aggregation, spatial thinning or background adjustment was applied. The source climate rasters have 10 arc minute resolution. The lines represent empirical 10th–90th percentiles. Variance ratios use the full observations, including both tails.

In C. vulgare, all 27 states spanned greater multivariate climatic variance in the introduced range under both weighting schemes. In C. arvense, all 27 states occupied a wider range of annual precipitation and precipitation seasonality by variance, while the variance of temperature seasonality contracted in all 27. This contrast is descriptive. Variance depends on the climate product and availability adjustment, and the pattern across states does not by itself establish phenotype-specific sorting.

## 再現
[Actions 49775346720](https://github.com/zuizui0223/azami/actions/runs/49775346720) 1634fba951d69c4f77fc7e69dc2769382c94cd80。full.zip は artifact 16987970514。check.zip は前回の入れ替え検定の出力。python validate.py と python fig.py で集計検算と作図。依存は numpy, pandas, matplotlib。full.pyはリポ内のflower_profiles.py。full_profiles.csvは各群の観察数・中央値・分散・分位点等。ratios.csvは移入域分散÷在来域分散。pc_traceは在来で標準化した3主成分の分散和。stateの順序は彩度・角度・輪郭。solarはCSVでkJ、図でMJ。記録重みを主図とし、観察者均等重みを感度分析とした。母集団は野生記録297,622件のうち対象域と3形質・気候情報のそろう161,089件。個票は含めない。
