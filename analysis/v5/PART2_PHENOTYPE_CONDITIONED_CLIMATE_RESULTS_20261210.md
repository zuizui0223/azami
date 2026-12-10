# B completed — continuous phenotype-conditioned climatic occupancy (2026-12-10 JST)

## Verified empirical execution
[Run 48467937775](https://github.com/zuizui0223/azami/actions/runs/48467937775), job148884618780, source ff84961e, all steps SUCCESS. Downloaded and opened actual local artifact 16362914964; SHA256 73d9c9b1bf14fc9b680a849d3caa2f531ef8a1a82649720564958d5c7091ffb3 matches API, six ZIP members CRC pass, COMPLETE receipt. Read all 1568 variance rows, 1568 heldout score rows, 16 partition support rows, 48 validation support rows and 2 cohort rows. All partition and validation gates passed; 161089 original source observations (CA native45875/introduced40577; CV30560/44077). No duplicate partition keys. Max total=within+between error 3.88e-14, max fraction identity error 2.47e-14, trace sum error 1.78e-15, no nested-subset variance monotonicity violations. All 48 fold/weight rows evaluated; pooled target counts recover every eligible original observation under each weight. Score gain identity max error1.35e-15. Of 1568 score rows, 672 marked limited spatial replication; no new p values or intervals. This is aggregate verification, not independent private-source refitting.

## 1. Climate variance conditional on noisy continuous capitulum phenotype
All observations, original species-native standardization, fixed Gaussian h=.5 and .25 trait-space deposition, all seven nonempty projections. Let Z be the smoothed lattice-valued phenotype-neighborhood draw associated with an observation. Per axis use Var(X)=E[Var(X|Z)]+Var(E[X|Z]); sum diagonal components across standardized climate axes to obtain covariance trace. The reported between fraction is the conditional-mean component of this empirical smoothed joint distribution. It does NOT estimate individual niche width, all environmental information in phenotype (variance/non-mean information can remain), genetic adaptation, or trait-caused environmental access. A small fraction can reflect incomplete trait dimensions, smoothing, image noise or weak association. All 16 fixed species/range/scope/weight partitions successful.

| species/range | annual5 between fraction record / observer | annual3 | flowering3 |
|---|---|---|---|
| CA native | .005877/.005628 | .005235/.005348 | .019139/.020121 |
| CA introduced | .002654/.003396 | .002657/.003155 | .012657/.012690 |
| CV native | .006628/.005314 | .005872/.004942 | .049323/.030796 |
| CV introduced | .006541/.007262 | .005507/.006036 | .027820/.024009 |

Within-phenotype component >99% of annual trace in every whole-range species/range/weight, and 95.07–98.73% for flowering. CA south only 960 records/4 blocks, higher descriptive annual5 fraction .047800/.056573, flowering .052204/.068471; do not generalize pooled >99% to all geographic subgroups. CV south annual5 .007630/.009727 and flowering .022042/.026578. Separate subgroups have different climate variance and effective support.

## 2. Difference between contemporary ranges: exact arithmetic, not a temporal or causal decomposition
This post-processing takes the differences of existing trace components on the same native scaling; no model, additional thresholds, or tests. The empirical covariance trace may rise even if HDR volume does not, especially CA; do not conflate annual covariance trace with climate niche expansion or physiological breadth. Joint phenotype comparison:

| species/weight/domain | introduced minus native total | within | between | within / total difference |
|---|---:|---:|---:|---:|
| CA record annual5 |2.108233|2.118750|-.010516|1.004988|
| CA observer annual5 |1.828589|1.833841|-.005252|1.002872|
| CA record annual3 |.360817|.367589|-.006772|1.018770|
| CA observer annual3 |.090941|.097702|-.006761|1.074342|
| CA record flowering3 |.874939|.883311|-.008372|1.009569|
| CA observer flowering3 |.752681|.763176|-.010495|1.013944|
| CV record annual5 |8.347018|8.292854|.054164|.993511|
| CV observer annual5 |8.528583|8.457429|.071155|.991657|
| CV record annual3 |3.490887|3.472760|.018127|.994807|
| CV observer annual3 |3.440806|3.416800|.024006|.993023|
| CV record flowering3 |1.813736|1.827787|-.014051|1.007747|
| CV observer flowering3 |2.025312|1.993660|.031652|.984372|

All 12 total differences positive; all 12 within contributions account arithmetically for at least 98.4% of the total difference (ratios above 1 arise when between component decreases). This does NOT mean a fixed phenotype broadened its individual tolerance, that within-neighborhood conditional distributions remain unchanged, or that the between term is a causal effect. The marginal weights of Z and climate conditional moments can both differ between present ranges. Native and introduced sample composition, scale, availability and measurement differ; no ancestor or temporal before/after. Use wording: 'Greater observed climatic variance in the introduced samples resided predominantly in the within-phenotypic-neighborhood component.' Not '98% of invasion was caused by phenotypic generalism.' No confidence interval on change.

## 3. Whole and module projections
Between fraction (%) for single traits and joint, full record weights, scope all:
| species/range/domain | angle | chroma | outline | joint |
|---|---:|---:|---:|---:|
|CA native annual5|.0722|.2811|.1334|.5877|
|CA introduced annual5|.0215|.0491|.0241|.2654|
|CV native annual5|.0303|.3868|.0929|.6628|
|CV introduced annual5|.0341|.4291|.0710|.6541|
|CA native flowering3|.1802|1.1070|.3980|1.9139|
|CA introduced flowering3|.2274|.5145|.3811|1.2657|
|CV native flowering3|.7213|4.0638|.1397|4.9323|
|CV introduced flowering3|.3407|2.3244|.0819|2.7820|

All two-trait and observer-weight rows retained in variance.csv. Chroma yields largest single-trait point fraction for these 8 whole-range domain combinations; no formal module contrast, no implication that colour alone causes climate variation. CV flowering full-record single-axis between fractions in the joint trait partition: native precipitation .014496, radiation .057202, previous-month Tmax .076271; introduced .006395/.044942/.069321. These are per-axis descriptive conditional-mean variance fractions, not signed environmental slopes. No selective choice of a climate variable or phenotype class. Annual3 lower fractions likewise <1% whole ranges. 

## 4. Disjoint spatial-fold and observer-half prediction
Fixed three historical spatial folds x two global observer halves. Training excludes both target geographic blocks and target observer IDs. Train-only scales and unconditional mean baseline, same seven smoothed trait subset regressions. All 161089 evaluated in each weight; outside joint training trait HDR95 fallback to unconditional mean. Record-weight coverage CA native44542/45875 (97.09%), introduced39453/40577 (97.23%); CV native29884/30560 (97.79%), introduced43154/44077 (97.91%). All scores are mean normalized squared error in each training scale, not R² of the full-range variance partition. No independent evolutionary replicates, no inference from the number of positive fold gains, no p values.
| species/range/domain | all-target relative gain record / observer | positive fold-half gains record / observer out of 6 |
|---|---|---|
|CA native annual5|+.004908/+.002656|4/2|
|CA introduced annual5|-.002114/-.001399|1/2|
|CV native annual5|+.003397/+.000039|4/3|
|CV introduced annual5|+.007213/+.006404|4/3|
|CA native flowering3|+.008401/+.007814|6/6|
|CA introduced flowering3|-.002701/-.000413|2/2|
|CV native flowering3|+.048628/+.028420|5/6|
|CV introduced flowering3|+.025055/+.019275|6/6|

On joint-HDR supported records directions generally unchanged (see full heldout_scores; CV native observer annual +.000026, nearly zero). CV introduced flowering all six fold-half gains positive under both weights, ranges record +.013624 to+.066181, observer +.010503 to+.045125. CV flowering3 record/observer gains for angle/chroma/outline and joint respectively:
- native +.006520/+.003862, +.045846/+.027886, -.000007/-.000099, +.048628/+.028420.
- introduced +.002556/+.001933, +.023659/+.018766, -.000058/-.000256, +.025055/+.019275.
CV chroma+angle gain native +.048985/+.029548, introduced +.025083/+.019634; adding outline does not consistently improve. All six introduced fold-half gains for chroma and joint positive under both weights; same for angle (small). Native CV chroma 5/6 record and 6/6 observer. Directional replication is evidence of a small reproducible association within each range under this fixed predictor, not a demonstration of native-to-introduced transfer, climate effects on pigment, fitness, or genuine anthesis exposure. CA native flowering weak but positive across six fold-halves, CA introduced no pooled improvement. Annual gains small and inconsistent across folds. No claim of a significant species contrast or decline due to invasion. The heldout comparison trains within each range, NOT the earlier failed native-only climate-to-phenotype transfer. Other 672 small-spatial-support rows retained.

## Final interpretation and stopping decision
A demonstrated extensive sharing of observed capitulum phenotype distributions across unconditioned climate displacement, including native regional calibration and depth balancing. B now specifies that the large between-range differences in observed climate trace lie overwhelmingly in the within-smoothed-phenotype component; all three representative photographic traits jointly distinguish little of annual climate, while CV flowering climate has modest reproducible conditional-mean information, predominantly associated with chroma. Thus the evidence favors broad climatic occurrence within similar observed floral phenotypes over strong environmental sorting among distinct capitulum phenotypes in these two cases, with a nonzero and trait-specific flowering-period association. It does not establish physiological generalism, individual niche variation, ecological fitting as a cause, selection or genetic mechanisms. Part I previous breadth and weak among-taxon association remain distinct. Both species differ in reproduction/sex and observation patterns; no sex/stage labels or independent image calibration. No further modeling justified to search for stronger association. Preserve full earlier R3/R4, nulls and support failures. Next independent evidence priority is blinded sex/stage and photographic measurement audit; not implemented or represented as available. Manuscript/main unchanged. 
