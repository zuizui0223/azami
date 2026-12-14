# 気候重み最適化の数値修復記録

初回固定commit：fa554789c42ed83ea5305a0174b5afc2815039a6。初回run：49314458443。artifact：16768782533、SHA-256 a5d5cb19cf6840b2edd86108778cc0b4f07b0e64a2c90008f08cd6775611085c。

初回の効果量を確認した後、C. arvenseの気候のみのlogistic fitがL-BFGSの3000反復上限に達し、収束警告が残っていることを確認した。C. vulgareは1893反復で正常終了した。初回の表・判定は保存する。

この修復では、収束しなかった場合だけ同じfitからwarm startでnewton-choleskyへ移る。特徴量、等域class weights、C=1e6のL2目的関数、tol=1e−9、反復上限3000、確率floor、共通気候target、距離、k=512、形質、空間fold、MC seed、bootstrap seed/回数、判定基準は変更しない。正常終了したfitはそのまま使う。単なる反復上限の増加や別の統計モデルの探索ではない。

新しい形質予測の前に、気候のみで次を確認する：

- 同じ目的関数 J=sum(a_i*[logaddexp(0,eta_i)−y_i*eta_i])+||beta||²/(2*C*N) が初回fitより増えていない（丸め許容1e−12）。a_i=0.5/n_domain。
- 独立計算したgradient最大絶対値が1e−9以下。gradientは z.T@(a*(expit(eta)−y))+beta/(C*N)、切片はresidualの合計。
- ConvergenceWarningがなく、すべてのwarningと両solverの反復数、目的値、gradient、target重みのL1変化を記録する。内部solver fallbackがあっても記録を隠さない。

数値証明が通らなければ、新しい形質予測には進まない。通れば同じ解析を1回再計算し、正常終了済みだったC. vulgareの結果が初回と一致することも照合する。依存の4数値ライブラリは初回実行版へ固定する（NumPy2.5.5、pandas2.3.3、SciPy1.18.1、scikit-learn1.10.0）。

これは結果を見た後の数値実装修正として明記し、新たな独立検定や結果を見る前の変更とは呼ばない。初回に予測改善の弱まりが支持されなかったことも保持する。

参考：[scikit-learn LogisticRegressionのsolverと目的関数](https://scikit-learn.org/stable/modules/generated/sklearn.linear_model.LogisticRegression.html)。
