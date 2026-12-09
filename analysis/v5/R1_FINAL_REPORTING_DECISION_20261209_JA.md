# R1 最終報告方針（2026-12-09 JST）

## 採用判断
著者の「PR209はいらない」「PR205/206の地理・節調整、収斂・放散との接続を確認したい」という方針を踏まえた報告用仕様。既存の [採用仕様](R1_LITERATURE_GROUNDED_ADOPTION_20261209_JA.md) を維持し、PR209を主解析から外す。元の推定対象を尊重し、肯定結果の数を基準に選ばない。追加のモデル・尺度探索を終了。R2–4、main、投稿原稿本体は未変更。

## R1の一つの問い
急速な放散を経験したアザミ属で、観測される頭花形質の多様性は分類階層にどのように配分され、現生の気候分布とどのように対応するか。収斂を前提にせず、分化・類似のどちらも評価する。

## 本文の3パネル
| Panel | Estimate and support | Interpretation |
|---|---|---|
| A | 157822 observations, 242 taxa, equal-taxon empirical within-taxon trace fraction 70.47% [66.65,74.24]; angle+chroma 65.50% [61.53,69.54] | Large within-taxon share of observed variation, not genetic or verified individual-level variance |
| B | PR205 242 taxa, 29161 unordered dyads; density beta .037184 [.019746,.054621], HDR .030027 [.014088,.045966] | Weak positive whole-range climate–phenotype distribution association under specified covariance |
| C | PR206 78 taxa, 103962 local dyads; density beta .022541 [-.072680,.117762]; HDR .018866 conditional model interval [-.161436,.199169], complete deletion interval unavailable | Common within-taxon association unresolved; no proof of absence |

B/C density overlap primary, HDR robustness metric. B/C fixed original common feature scaling, h=.5, 5D climate cosine affinity and 3D trait density overlap. The slopes have different standardization references, support and estimation units: separate panels and explicit labels, not a common-axis formal comparison. A bootstrap interval, B covariance-refit modeled-block deletion sensitivity and C two-stage conditional meta covariance-refit sensitivity are not interchangeable calibrated confidence intervals. C HDR lacks full block interval (24/25). Do not plot incomplete interval as if complete. A includes 36 singleton taxa; the all-records observed mixture is not an unbiased population phenotype distribution. C attrition exactly 161 below 40 observations, 2 graph, 1 rank/df, from 242 to 78. A/B and C are overlapping-source results, not independent replication.

B controls pair record counts, cross-range RMS geographic separation, section fixed indicators and shared-taxon/known-section/900–2000 km sampled-range spatial covariance. Known historical sections for 100/242. C first stage per-taxon adjusts log geographic distance, effective n and radii with regional endpoint, spatial and shared-record covariance; second stage section (62/78), sampled-range spatial and taxon random slope covariance. Geographic deletion sensitivity for B retains signs in six matched comparisons, with attenuation. C includes variance boundaries. Molecular-tree panels in B (41 North America, 12 Japan) unresolved; C North America 26 unresolved, Japan 3 insufficient. Never label global results phylogenetically corrected. Sparse source sampling and photo measurement error remain.

## PR209 and prior alternative results: supplement
Numerical repair run [48282688332](https://github.com/zuizui0223/azami/actions/runs/48282688332), job 148229126443, artifact 16273466096. Runner logs confirm exact HDR replay, both full fits pass original numerical gates, density objective gap 0.0; 25/25 fixed-variance deletions each metric/term. Results read from job log, not an independent artifact byte/CRC audit at this checkpoint. Common-region contrasts in percentage points trait overlap per +.1 climate affinity:
| metric | within | among | among-minus-within |
|---|---|---|---|
| density | .163369 [-.147170,.473909] | .001508 [-.094078,.097093] | -.161861 [-.526335,.202612] |
| HDR | .177929 [-.065836,.421694] | -.004074 [-.107086,.098937] | -.182003 [-.487493,.123487] |

All deletion sensitivity intervals include zero. No formal support for hierarchy difference or equivalence. Regional common-support estimand is not whole-range PR205, PR209 computational anchor/pair subsampling and overlap weights change the comparison. Keep as transparent supplementary sensitivity, not a replacement or proof of scale effect. V14.3 positive broad-region median comparisons and V16.8 retained as distinct spatial/support estimands. No selective exclusion of nulls.

## Text for Results (candidate)
Across 242 accepted taxa and 157,822 native-range observations, within-taxon variation accounted for 70.5% of the standardized multivariate observed trait variance under equal taxon weighting (taxon-resampling interval 66.6–74.2%). The within-taxon component remained predominant when the outline proxy was omitted (65.5%). Across taxon pairs, overlap in observed phenotypic densities was weakly positively associated with climatic distribution similarity after accounting for sampling effort, geographic distance and specified spatial and taxonomic dependence (standardized slope 0.0372; covariance-refitted block-deletion sensitivity interval 0.0197–0.0546). In the regional comparison within the 78 adequately sampled taxa, a consistent association was not resolved (0.0225; conditional second-stage block-deletion sensitivity interval −0.0727–0.1178). These associations describe different spatial and taxonomic units and are not a test of a difference between slopes.

## Study system / evolutionary discussion
Moreyra et al. (2025), Molecular Phylogenetics and Evolution 204:108285, https://doi.org/10.1016/j.ympev.2025.108285 (original article rechecked): 350 nuclear loci, 299 plants of 251 taxa in the Carduus–Cirsium group; separate rapid Pleistocene radiations in North America and Japan associated with dispersal, geographic isolation and ecological specialization. Do not equate all 251 taxa with Cirsium alone or prove adaptation from estimated diversification.
Ackerfield et al. (2020 online), Journal of Systematics and Evolution, https://doi.org/10.1111/jse.12692 (original article rechecked): hypothesized repeated woolly involucral bracts in distinct alpine lineages and convergence in hummingbird-associated capitulum/floral characters. These traits and historical hypotheses are not the same as the three image-derived axes measured here. They motivate but do not independently validate this result.
R1 supports coexistence of broad within-taxon observed phenotypic repertoires and weak climate-associated whole-range phenotypic resemblance among taxa. This is consistent with environmental sorting or convergent adaptation, but also ancestral retention, hybridization, plasticity and sampling. Rapid radiation is historical context; neither independent evolutionary transitions nor phenotype-dependent fitness are identified. R2 should identify signed associations, not infer a selection mechanism. R3/4 ask whether the contemporary native repertoire is shared and reweighted in novel climates, not demonstrate adaptation from standing genetic variation.

## Reporting stop
Proceed to Figure 2 (A stacked variance fractions for joint/trait/two-domain sensitivity, B/C separate density-overlap slope displays with support annotations, HDR and tree panels in supplement), Methods and Results synchronization. Keep original observations private. The outline aspect proxy is rotation-sensitive, and angle is image-referenced; chroma is photographic CIELAB. A's two-domain sensitivity does not validate B/C. Do not describe all axes as actual biological morphology or infer true posture, pigment or function; if making such a claim, independent measurement validation would be necessary. No new model needed for the restricted observed-distribution claim. Only the reporting decision and candidate Results text are recorded here; no figure rendering, main merge, or manuscript replacement performed.
