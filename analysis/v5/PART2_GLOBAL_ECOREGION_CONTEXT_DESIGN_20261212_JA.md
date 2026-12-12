# Part II 全球エコリージョン・生物群集コンテキスト（2026-12-12）
著者提案：競争環境も変わる可能性があるため、全球を維持したまま政治的TDWG3でなく自然の生物地理区を利用。PR273 c65738daから分離、元161089写真観察、元5気候軸・BIO4・在来q20/80形質カテゴリ・BIO4 q05/95・D1重みを保持。74地域/北米限定なし。新しい変数探索、Part I/main/原稿変更なし。
## 第一段：実データでエコリージョンとの接続
Dinerstein et al. 2017 doi:10.1093/biosci/bix014, RESOLVE Ecoregions2017 原提供URL https://storage.googleapis.com/teow2016/Ecoregions2017.zip (参照: https://developers.google.com/earth-engine/datasets/catalog/RESOLVE_ECOREGIONS_2017 ; https://ces-unsw-edu-au.github.io/cesdata/docs/ecoregions/global/RESOLVE-ecoregions)。846陸域区分、14 biome、8 realm。元ZIPは現ローカルDNS不可のため未取得。既存認可jobで公的データ取得、ZIP CRC/SHA/bytes/列/CRS/陸域ECO_ID・biome・realm数確認。元観察の座標はローカルpoint-in-polygonのみ、外部APIに送らない。非陸域/不明/複数異なるIDへの一致を区別しunknownとして全体解析に保持。近傍に強制割当しない。無効geometry修復と件数記録。既存D1 replayとPR273のBIO4帯の質量/全9カテゴリ・偏回帰係数を再現してから生態解釈。
## 固定集計
両種全在来/移入観察、2背景×2重み、raw/common availability。各eco・biomeへの分布質量と全3形質の平均・カテゴリ頻度・BIO4尾部を集計。少数観察者(<10)群は両域の共通集計上でpoolする（観察の除外なし）。エコリージョンIDが在来/移入で共通しない場合が多いので、そのIDの直接的域間差や移入履歴は推定しない。
1. BIO4-形質共分散をエコリージョン内と間、biome内と間に厳密分解。元の他4気候軸を先に除去した残差の共分散とBIO4残差分散も分解（global partial slopeの数学的帰属、固定効果回帰と同一ではない）。未知区分含む。各域内、全3連続・9カテゴリ。共分散・分散の和とPR273回帰の再現。
2. biome×固定BIO4帯で同じ気候帯の形質頻度を比較。共有質量min(pN,pI)による標準化、native条件頻度固定移植、未支持セルの0–1境界を記録。比較相手の域に対応がなければ未支持、同じbiomeは同じ植物群集/厳密気候一致とみなさない。少数セルは共通pool、全記録は重み付け計算に含める。分布の数学的分解のみ、p値探索・新SDMなし。
3. 高彩度頻度増加と低BIO4占有の寄与がどのeco/biomeに集中するかを各域のjoint massから比較。単一の特定生態系の仮説を結果から選ばない。
## 第二段：独立した生物群集情報（今回未実行）
Suwa & Louda 2012 Oecologia doi:10.1007/s00442-011-2207-6：CVとC. altissimumの競争×食害操作、開花・生存・成長の制限。Eckberg et al.2012 doi:10.1890/11-1583.1：CVの初期定着に対する植食・繁殖体供給。色型別効果は両研究未測定。Fridley et al.2007 doi:10.1890/0012-9658(2007)88[3:TIPRPA]2.0.CO;2：invasion paradox、種数と侵入性はスケールで逆転し得る。エコリージョンの種数を競争強度と同一視しない。
sPlotOpen Sabatini et al.2021 doi:10.1111/geb.13346 (95104 vegetation plots, species cover/abundance、plot size/date/layers, global but uneven and 1888–2015)。第一候補は草本植生の被度・群集の高さ・同属/機能類似群の被度、焦点種自身を除外。plot area/vegetation type/data source/調査年月/被度定義の一致、対象ecoとの重複、標本不足を先に監査。局所被度は競争のproxyであり直接測定でない。GIFT doi:10.1111/jbi.13623 および doi:10.1111/2041-210X.14213 の地域種リストは地域種プール/組成の補助、局所共存・競争の代理にはしない。送粉者競争は開花期重複・花資源/訪花者共有が必要、植生競争と別の経路。既存PR218独立pollinator supportも再点検してから次段。
## 判定
競争がニッチ占有と形質頻度の非同調に関与する可能性：同じ気候条件で群集構造による頻度差が観測され、独立植生資料で再現できるか。高競争が高彩度を促すと予め断定しない。色素・繁殖・競争の直接的な適応度差は未測定。第一段ではエコリージョン関連性を検討するだけ。全手順はaggregate-only、原観察ID/座標/撮影者IDを公開しない。元推定式と原稿の採用結果は変更しない。
