# R4 — independent-observer local repertoire structure: verified results
2026-12-09. Completes the fixed diagnostic in [PART2_R4_LOCAL_REPERTOIRE_STRUCTURE_DESIGN_20261209.md](PART2_R4_LOCAL_REPERTOIRE_STRUCTURE_DESIGN_20261209.md). Author requested a clearer R4 beginning from the original significant CV climate–trait rarity association. R4 is not locked into a positive biological claim; original R3 remains unchanged.

## Execution and aggregate audit
[Run 48319533530](https://github.com/zuizui0223/azami/actions/runs/48319533530), job 148357959509, source ff0b95e6, SUCCESS. Artifact 16292403311 downloaded; SHA256 98f4aa4c3e60f4bc0ec83dd452cd0b93c130156abba946507c27feb9976622be matches GitHub; all six ZIP entries CRC pass. Read all six files: receipt COMPLETE, 2 historical replay rows, 6 support, 504 slope (420 conditional pointwise; 84 insufficient), 96 profile, 36 observer holdout rows. Verified north/south count partitions exactly; signed-gap slope identities maximum error 2.22e-16 and holdout gain arithmetic 1.85e-15. No source-level record refit outside authorized runner. Original geographic32 rho CA .0615819104 (p=.455), CV .1512881305 (p=.005; original Holm2=.010) reproduced; no R hypervolume set refit, new p-values or independent biological replication.

## 1. Support and estimand
Fixed historical 32 native Gaussian cell references. All original 161089 joint-eligible photos retained for scoring; 84654 introduced. Only localities with >=8 distinct observers in each globally disjoint observer half enter the diagnostic; not independent plant populations. Coverage:
| Species/scope | All records / localities | Eligible records / localities | Eligible blocks |
|---|---:|---:|---:|
| CA all | 40577/897 | 35834/258 | 11 |
| CA north | 39617/836 | 35289/249 | 9 |
| CA south | 960/61 | 545/9 | 2 |
| CV all | 44077/1188 | 38369/329 | 20 |
| CV north | 36828/918 | 32813/275 | 11 |
| CV south | 7249/270 | 5556/54 | 10 |
The support requirement excludes many sparsely observed localities (CA eligible 28.8% of localities; CV 27.7%, despite retaining 88.3% and 87.0% of records). Thus the test targets well-observed localities; does not prove that sparsely observed localities lack climate associations. The common rarity mid-CDF uses the full introduced observation score distribution; unlike earlier separately reranked summary scores. Observer equal weights, support restriction and common score transformation all differ from original R3. No single-factor attribution of the historical discrepancy to observer bias or artificial medians.

## 2. Climate association fails the local representativeness audit
All-locality slopes, both observer halves averaged, controlling for geographic log distance and destination/block/hemisphere. Rarity expressed as percentile fraction relative to all introduced observation scores. 399 fixed conditional block bootstrap draws, pointwise intervals; no new multiplicity-adjusted test.
| Species/mode | Rarity of coordinatewise median | Rarity of observed vector nearest median | Mean of observation rarities |
|---|---|---|---|
| CA all observers | -.008527 [-.078131,.024256] | -.016544 [-.111686,.026474] | -.037438 [-.095935,.006757] |
| CA rarefied | -.016418 [-.056447,.007609] | -.037868 [-.118210,.008513] | -.032531 [-.075934,-.000364] |
| CV all observers | -.014206 [-.100597,.049834] | -.045151 [-.183020,.053335] | -.042242 [-.106669,.017840] |
| CV rarefied | -.017120 [-.105561,.037609] | -.067800 [-.178760,.001687] | -.044581 [-.125520,.022621] |

CV primary median-minus-mean climate slope +.028037 [-.037603,.095474]; observed-nearest-minus-mean -.002909 [-.103765,.085587]; median-minus-observed-nearest +.030946 [-.010980,.083232]. Rarefied last gap +.050681 [.009808,.092251], a descriptive depth-dependent signed gap, not evidence that the original positive association was solely synthetic or biological. Both primary CV median and nearest-observation slopes differ in sign between observer halves (median -.045543/+.017131; nearest -.117016/+.026713), each primary interval crosses zero. No stable positive relation. CA rarefied negative mean rarity/trace endpoints not promoted: primary intervals include zero, no selection from the 504-slot results. The all-observer CV trace slope -.333130 [-1.617183,1.129978] also lacks support.

CV primary southern median -.088022 [-.259891,.075076], nearest -.128980 [-.404833,.076127], mean -.096783 [-.236005,.026249]; northern .033760/.009760/-.005790, all intervals cross zero. Southern geo slopes .007055/.004662/-.009373, also uncertain. All-region CV geo slopes -.002908/-.000070/-.001583, all cross zero. CA south fails support. No direct hemisphere interaction or claim of different slopes. Previous common-support direct hemisphere comparisons remain controlling.

## 3. Raw traits predicted from other observers
Other-observer local median versus the average of other eligible-locality medians within the same stratum, excluding target locality. Squared error per three native-SD-scaled traits, not classification or log density. Both directions averaged, localities equally weighted within strata.
| Species/mode | Test localities / blocks | Local MSE | Other-localities MSE | Gain = other - local [95%] |
|---|---:|---:|---:|---|
| CA primary | 256/9 | 2.138241 | 2.047333 | -.090907 [-.128269,-.049102] |
| CV primary | 323/14 | 2.545321 | 2.461813 | -.083508 [-.134565,-.029364] |
| CA rarefied | 256/9 | 2.317202 | 2.130809 | -.186394 [-.255329,-.122737] |
| CV rarefied | 323/14 | 2.833269 | 2.596389 | -.236879 [-.322342,-.152358] |
CV southern primary 52 localities/8 blocks gain -.050086 [-.144640,.039630], rarefied -.174455 [-.304027,-.048472]. CV north 271/7, no interval; CA south8/1, no interval. Additional holdout exclusion due to strata with fewer than two eligible localities. Thus no predictive advantage of this unshrunk local median under the specified loss and baseline. The benchmark averages many locality centers and has a shrinkage/estimation-variance advantage; it is not an equal-depth local-versus-regional estimator or a formal proof of absent local structure. Squared error favors conditional means, not medians; no conclusion about distributional differences or complete absence of population differentiation. Disjoint observer identities do not guarantee independent plants, locations, photo biases or phenophases.

## 4. Clear result of the diagnostic, not a new mechanism
Typical center rarity is lower than average observed rarity in both species even on a common scale. Primary CA median .068595, nearest measured vector .121113, average observation .475747; CV .058359, .103665, .466651. This is descriptive, partly expected from construction: the rarity transform uses the native KDE and representative vectors concentrate near central combinations. The difference is not evidence that local climates cause lower rarity, that a specific head bears the three traits, or that median vectors are necessarily unobserved. Depth-matched median rarefaction increases mean rarity (CV .122105 vs .058359); this does not rescue climate association.
R3 locked R geometry remains 98.31%/81.53% directional sharing with original intervals; historical CV rho=.151288 remains a genuine historical cell-summary result, with explicit evaluation-order and observer/support sensitivity. R4 candidate local central reorganization lacks support; do not present it as a positive second biological finding or choose a favorable subset. Earlier observation-level CV low-chroma deficit remains an exploratory, scale/weight-sensitive association, not a general consequence of R3. Prior expansion/pioneering and geographic/hemisphere outcomes remain inconclusive. Do not silently replace whole-space rarity with marginal chroma, fit more rarefaction thresholds or search additional positive models to rescue this test.

**Next scientific decision:** separate empirical finding (large observed phenotype repertoire sharing across climatic displacement) from competing explanations. A distinct future mechanistic test needs information not contained in the existing three photographic traits and annual climate rarities, e.g., independent population provenance, stage-calibrated observations or measured pollination/reproductive performance. Previously documented flowering-environment and candidate-source transfer limitations remain; do not rerun them as new evidence. R4's biological hypothesis is not resolved; this diagnostic is resolved negatively. No additional workflow launched, no manuscript/main edits, no raw or restricted records exported. All results, including unsupported and depth-dependent endpoints, preserved.
