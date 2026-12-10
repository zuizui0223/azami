# D1 completed — common environmental availability and smoothed floral phenotype (2026-12-10 JST)

[Run 48481122825](https://github.com/zuizui0223/azami/actions/runs/48481122825), job148928706462, head43097065 SUCCESS. Actual mounted ZIP16369897679 opened in container, SHA256 babc3757649f075fe21f65f9022076b9c48c01aa2e9fb2135d5c1ff6c7219143 matches API, all three member CRCs pass; COMPLETE receipt. Read all1188 comparison rows, no duplicate group/background/weight keys; 227 descriptive, 666 insufficient background points, 276 insufficient observations, 19 insufficient standardized ESS. Matched mixture L1 error <=9.95e-16, matched trait marginal error<=3.10e-19, no TV-bound violation. Actual prior C ZIP16369150226 hash ac6a6d5b601f0956d17a3cb61cfa12029a34cd22532f2f978f629e66d717d6dc and CRC verified; all227 supported D1 raw annual TVs replay C to7.78e-16. Aggregate arithmetic and source-run completion verified, not an independent private-source refit.

## Whole-range results
All 161089 complete raw records; annual PC3 in original full-native scale, fixed h=.5/.25 feature quadrature. Common available environmental mass is min(bN,bI) on density-floor common support. Apply corresponding factor to the product-kernel joint and then equalize the resulting smoothed trait marginals. Distinct from raw occupancy C and previous regional ecospat. Values are descriptive TV, not causal proportions or inferential tests.
|species/background/weight|raw TV|analogue-restricted TV|shared background mass|background-standardized TV|background and trait standardized TV|common adjusted trait mass|native-to-target availability reconstruction TV|
|---|---:|---:|---:|---:|---:|---:|---:|
|CA 200km record|.751983|.751035|.400778|.523422|.522793|.945462|.481114|
|CA 200km observer|.752251|.751112|.400778|.518433|.518201|.943938|.482587|
|CA full WCVP record|.751983|.751094|.424388|.527997|.527472|.947052|.526364|
|CA full WCVP observer|.752251|.751242|.424388|.525600|.525477|.944161|.533840|
|CV 200km record|.619532|.607606|.432934|.323615|.324616|.930202|.419033|
|CV 200km observer|.619966|.606150|.432934|.329412|.330617|.938911|.440836|
|CV full WCVP record|.619532|.606735|.383722|.346748|.347984|.931253|.438526|
|CV full WCVP observer|.619966|.605088|.383722|.349244|.350684|.940810|.458523|

In the two primary record-weight comparisons, common-analogue occurrence mass native/introduced CA .994215/.998905 and CV .960089/.983471. Final joint retained mass CA .355575/.392816, CV .301859/.564019; final effective record sizes CA29853/32120 CV16729/37323; effective observer sizes CA1467/2054, CV1093/2412. Availability standardization reduces raw climate TV but leaves substantial residual; final trait standardization changes TV by at most .001440 across eight whole-range specs. Native disjoint observer-half final TV .0204-.0428 (CA) and .0227-.0462 (CV), different calibration support. No equivalence test. Differences in TV between stages are NOT additive attributed shares of niche shift, and a nonzero final TV may reflect effort, non-equilibrium, omitted traits, background definition, smoothing and source history. Availability-only reconstruction is retrospective, not held-out prediction: 200km recipient background uses current recipient occurrence knowledge.

## Regional support and comparison
49 comparison groups have all four background/weight specifications; 14 introduced TDWG3 groups (CA6: ABT,ASK,BRC,ONT,QUE,SAS; CV8: ABT,BRC,CPP,NSW,ONT,QLD,QUE,TEX) and21 native TDWG3 leave-region-out groups (CA12/CV9). This is a small subset of C's 124 depth-eligible recipient regions. In particular, >=200 background mesh point gate excludes many small botanical regions; no post hoc relaxation. CA3/6 and CV5/8 of these introduced groups are flagged limited coverage (<.10 shared background mass or <.50 occurrence mass). Native controls are not matched experimental invasion controls.

On the common four-spec roster, equal-region means (200km record):
|species/comparison|groups|raw TV|analogue TV|background TV standardized|background+trait TV|mean common adjusted trait mass|
|---|---:|---:|---:|---:|---:|---:|
|CA intro|6|.830795|.779830|.554551|.554575|.869788|
|CA native leave-out|12|.736697|.654932|.324888|.325562|.893711|
|CV intro|8|.831915|.706338|.370711|.371060|.879806|
|CV native leave-out|9|.732273|.641891|.311608|.322839|.864635|

Full WCVP record final mean CA intro .585358/native .352807, CV intro .387401/native .348290. All-four-spec intro TDWG3 trait-matching deltas within about .011 absolute; do not extrapolate to unsupported regions. Across all227 supported specifications 212 have |delta|<=.01, maximum .121001 (native leave-out), so not a universal no-change result. Background-standardized residuals are larger in some introduced comparisons than in native controls, but support and geographic composition differ; no inference of introduction-specific evolution. Retain all flags and nulls.

## Next step
D1 supports a narrow independent geographical transfer diagnostic at broad whole-range support. Use WCVP area quadrature without test-occurrence-derived 200km buffer, fixed spatial block/observer split, training-only scaling, standard penalized presence-background relative intensity and one fixed continuous-phenotype mixture extension. A recipient mark calibration must exclude held-out region and observer, and cannot be called native-only prediction. Observer effort remains imperfect; separately declare any target-group proxy and scoring measure. No conclusion of physiological niche or adaptation, no automatic trait-aware SDM improvement. All previous locks and manuscript/main unchanged.
