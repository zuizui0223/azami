# Part II R4 — phenotype redistribution in shared versus excess climatic mass: verified results (2026-12-10 JST)

## Execution and independent aggregate verification

Fixed design f619bdb2ed0a837e100286dc2c0501252811fd64, code a7c07b9d1e2be8ff195869b1f050878eb173515a, workflow b19f3ed8075cad6327b2eed568091ebe50265cf4. [Run 48502793503](https://github.com/zuizui0223/azami/actions/runs/48502793503) empirical computation complete; actual uploaded ZIP16381680855 SHA256 1781289d828125eaccadc39f1478e2d4ba94c74d3e07e659eb34f855fe3a0681 independently matched, all eight members CRC pass. COMPLETE receipt. All 33540 endpoint draws,16770 consolidated effects,2580 geometry draws,1290 geometry rows,780 summary rows,156 native-calibration rows and297 support rows read. Unique keys, full original group/weight/domain/endpoint coverage. Recomputed consolidated replicate means including exact NaN propagation (max discrepancy5.33e-15), all780 summary rows (2.22e-16),156 native-calibration rows (1.60e-16), signed component and arm-localization identities (max5.73e-14), mass/TV triangle identities (2.23e-16). Original A ZIP16363638749 and PR234 ZIP16377071557 hashes/CRC independently replayed; all297 support rows equal,1290 raw climate/trait overlap rows match <=6.67e-16 and15678 full endpoint rows replay <=4.39e-15. All source gates and model-free partition checks passed. Aggregate verification, not independent raw-data refitting or biological measurement validation.

Original full source cohort 161089; 215 previously supported comparison groups (2 whole range,4 hemisphere,8 TDWG1,124 introduced TDWG3 and77 native TDWG3 leave-out). No additional geographic/climate support selection. Each arm's observed climatic probability mass p_r is partitioned into shared m=min(p_N,p_I) with mass alpha and its own excess p_r-m. The shared environmental marginal is identical in the smoothed joint representation; excess environmental marginals disjoint to numerical precision. These are observed-density surplus components, not hard geographic or environmental categories or historically novel/available climate. All 13 fixed endpoints, full record/observer weights and four original disjoint depth16 draws retained. Linear full contrasts equal mass-weighted component contrasts exactly; variance/trace includes between-component mean term. Never reconstruct by multiplying averaged alpha and averaged component contrast across regions/draws.

## Whole-range focal endpoint: low-chroma frequency

Difference = introduced minus contemporary native, pp; L=excess difference minus shared difference. Negative L means a stronger relative low-chroma deficit in the excess climate component. Full support, both original weights.

| Species / weight | Climate | Shared mass alpha | Full difference | Shared difference | Excess difference | L |
|---|---|---:|---:|---:|---:|---:|
| CA record |annual3|.248017|-1.0190|-1.3206|-.9196|+.4010|
| CA observer |annual3|.247749|+.0400|-.5144|+.2227|+.7371|
| CA record |flowering3|.504267|-1.0190|-1.5460|-.4830|+1.0630|
| CA observer |flowering3|.471237|+.0400|-1.2354|+1.1768|+2.4122|
| CV record |annual3|.380468|-4.0733|-2.8149|-4.8462|-2.0313|
| CV observer |annual3|.380034|-2.2340|-1.7601|-2.5246|-.7645|
| CV record |flowering3|.496316|-4.0733|+1.3585|-9.4257|-10.7842|
| CV observer |flowering3|.481996|-2.2340|+2.4928|-6.6323|-9.1251|

Whole-range CV photographed-month mass-weighted shared/excess contributions record +.6743/-4.7476 pp and observer +1.2015/-3.4356 pp. The signed net deficit is carried by the excess component while the common component offsets it; not a causal decomposition. CA common deficit is larger in normalized magnitude than excess under both weights/representations; no analogous concentration of low-chroma depletion. The whole-range CV depth16 photographed-month point differences are +.4647/+2.5923 pp, L+2.1275 pp, i.e. do not reproduce the full-weight ordering; CA depth16 L-.1544 pp. Both whole-range annual depth16 groups flagged low ESS. Preserve depth16 contrary outcomes rather than select one result.

Whole-range flowering3 high-chroma difference (shared/excess) CA record +4.0606/-2.4044 pp, observer +4.0298/-3.3080; CV +3.8289/+7.7579, +2.7665/+6.9694. Corresponding mean chroma L CA -.163081/-.196528 native SD; CV+.219033/+.203366. These are all observed appearance endpoints, no general mechanistic sorting inference.

## Regional localization and ordinary native regional variation

Equal-TDWG3-region mean differences, all original 50 CA/74 CV introduced groups and 40 CA/37 CV native leave-out controls; pp. Full observer/record and depth16 with all original draws. All finite means shown, NA if any component undefined. 

|Species / weight|Climate|Intro shared|Intro excess|Intro L|Native L|Intro−native L|
|---|---|---:|---:|---:|---:|---:|
|CA record|annual3|-1.971|-2.245|-.273|+.773|-1.046|
|CA observer|annual3|-1.714|-1.667|+.047|+1.188|-1.141|
|CA depth16|annual3|-.498|-.810|-.312|NA|NA|
|CA record|flowering3|-2.432|-2.009|+.422|+1.350|-.927|
|CA observer|flowering3|-2.493|-1.264|+1.229|+1.667|-.438|
|CA depth16|flowering3|-2.524|-.339|+2.184|+3.501|-1.316|
|CV record|annual3|-2.748|-4.650|-1.902|+.550|-2.452|
|CV observer|annual3|-1.534|-2.924|-1.390|+.548|-1.938|
|CV depth16|annual3|NA|-2.907|NA|+.220|NA|
|CV record|flowering3|+2.358|-6.943|-9.301|-.580|-8.721|
|CV observer|flowering3|+3.295|-4.858|-8.153|-.922|-7.231|
|CV depth16|flowering3|+1.470|-3.698|-5.167|+.486|-5.653|

CV flowering3 L negative in 71/74 record,68/74 observer,67/74 both full weights,52/74 depth16,49/74 all three. Opposite signs (shared >0 and excess <0) in 41/74 record,38/74 observer,34/74 both,25/74 depth16; do not conflate sign reversal with localization in 71/74. Native controls L negative22/37 record,21/37 observer,15/37 both. Within CV target mean excess minus shared low-chroma frequency record -5.2323/observer -5.4815 pp, versus reference +4.0685/+2.6720 pp. Thus the negative localization reflects both target and reference components, not a common-garden or same-place causal climate effect. CA corresponding target +.4953/+.5387, reference +.0730/-.6903 pp; no comparable direct negative L. Regional comparison calibrated to ordinary native variation, not an invasion-specific causal effect.

At TDWG1, all six CV record L negative and five of six observer negative (Pacific observer +.007 pp); both hemispheres negative in both full weights. At four fixed depth16 draws, pooled CV contrast reverses, 4/6 broad groups negative and 1/2 hemispheres negative. Thus strongest support is full-weight regional and broad-scale observed distributions, not a uniform depth-insensitive effect. No new interval or significance tests. Retrospective leave-one-TDWG1-category-out sensitivity separately omitting a native or introduced category: CV flowering3 calibrated L ranges -13.4950 to -7.6068 pp record, -8.7162 to -6.6907 observer, -6.9952 to -3.6457 depth16 (7 omissions/spec); CA record -5.3264 to +.3596, observer -4.7306 to +.7767, depth16 -12.2798 to -.0380 (5/spec). These are descriptive sensitivity extrema, not intervals or a new adoption gate.

Support: all 215 selected groups retained; 348/1290 consolidated geometry rows flagged component ESS<8 in at least one original draw; 2 shared-component normalized consolidated outcomes unavailable (one CA native and one CV introduced annual depth16, 4 zero/tiny-mass draws). All linear unnormalized mass contributions retained. For CV photographed-month TDWG3 full observer 74/74 all component ESS>=8, full record72/74, depth16 only13/74; CA 50/50,48/50,8/50. ESS8-restricted CV L -9.448/-8.153/-0.688 pp respectively (record/observer/depth16), showing fixed-depth sensitivity is much weaker. Do not reselect smaller supported subset as primary or claim depth16 robust significance. No inference from 74 independent invasion events.

## Full repertoire and width: distinct additional information

Pooled joint trait TV (shared/excess) flowering3 CA record .053859/.057370 and observer .055247/.062386; CV .044613/.109951 and .051571/.091081. Regional equal-group trait TV excess can be smaller than shared (CV record .1761 vs .1807, observer .1767 vs .1938; CA also smaller), so low-chroma localization does NOT establish greater joint phenotypic dissimilarity throughout excess climates. Finite-depth shared TV high; avoid claiming all dimensions differentiate more.

At regional level, summed three-trait covariance trace difference (introduced target minus native reference) has smaller normalized contrast in excess than shared flowering3 component in both species/full weights. CA record shared/excess -.129521/-.748156, observer -.041853/-.681301; CV record +.260345/-.201468, observer +.233510/-.182070. Calibrated excess-minus-shared trace contrast CA record/observer/depth16 -.536522/-.497580/-.245261, CV -.317381/-.337915/-.166817; annual full-weight corresponding estimates CA -.187479/-.172037, CV -.072895/-.039725. At equal depth the same-direction regional means survive, but low ESS is widespread, pooled CV depth16 L+.077320 (flowering3), and ESS8 subset CV depth16 regional L-.005959. This is descriptive component variation, not evidence of selection, general bottleneck or loss of genetic variation. CV native-calibrated absolute excess trace differences are near zero/positive under full weights; it is their contrast to shared, not general contraction relative to ordinary native regions.

All 13 endpoints, regional native-calibrated L (flowering3; record / observer / depth16; means in native SD, variances and trace native SD squared, tail probability units):
|Endpoint|CA|CV|
|---|---|---|
|mean chroma|-.083490/-.084802/-.005664|+.193201/+.168602/+.116218|
|mean angle|+.000467/+.002231/+.055024|-.098753/-.097951/-.096810|
|mean outline|-.045665/-.060225/-.063140|-.025886/-.029377/+.004068|
|variance chroma|-.265775/-.224072/-.162751|-.119765/-.120846/-.146453|
|variance angle|-.045642/-.046452/+.004829|-.076105/-.071889/-.054931|
|variance outline|-.225105/-.227056/-.087339|-.121511/-.145181/+.034568|
|low chroma|-.009273/-.004380/-.013164|-.087208/-.072312/-.056531|
|low angle|-.011703/-.011904/-.011891|+.019316/+.020481/+.031376|
|low outline|-.011939/-.005192/-.017309|+.005335/+.004680/+.024536|
|high chroma|-.034180/-.033885/-.007436|+.041057/+.038730/+.039782|
|high angle|-.010024/-.012068/-.003687|-.025053/-.024490/-.019366|
|high outline|-.024780/-.029023/-.037981|-.001655/-.003714/+.000859|
|trace|-.536522/-.497580/-.245261|-.317381/-.337915/-.166817|

Full annual results and every draw/region in pinned artifact. All endpoints have been evaluated; no multiplicity-controlled discovery claim.

## Link to PR240 and Part II interpretation

PR240 run48502548334 both complete, actual CA16380349651 and CV16379744755 hash/CRC verified,216 effect,108 frequency,8 fit and12 support rows. Exact frequency decomposition identities within1.66e-12, introduced-minus-native point identities <=7.11e-15, all eight gradient certificates <=2.74e-10. Direct pooled observed low-chroma gap (observer / record) CA +.040048 [-1.912757,1.992854] / -1.019024 [-3.693950,1.655901] pp; CV -2.234043 [-4.669118,.201032] / -4.073326 [-7.527453,-.619200]. Model-dependent climate timing contribution to this gap CA -5.890459 [-22.917669,11.136750] / +.897821 [-15.095294,16.890936]; CV -6.535809 [-22.987157,9.915539] / -1.425607 [-15.110171,12.258957]. All contribution intervals include zero. This is a distinct fitted same-location uniform-month counterfactual, not the distribution partition. Neither approach identifies causal contribution of seasonality; annual3/flowering3 are different variable sets and scales, not a controlled time-resolution comparison.

R3: extensive measured phenotype-space sharing despite substantial observed climatic displacement, retained across broad scales and ordinary native regional calibration. R4: ask where the composition differs in this shared repertoire. In CV full-weight photographed-month distributions, lower frequency of the low-chroma tail and higher mean/high-tail chroma are localized preferentially in climatic excess relative to the shared component. CA is a contrasting case, without the same chroma-localization pattern; regional variance contrast is lower in excess components for both under full weights, but qualified by finite-depth support. This connects R3 and R4 directly without assuming all introductions converge or select high-chroma phenotypes. No proof that standing genetic variation facilitated establishment, that actual evolutionary changes occurred, that climatic nonoverlap is historically novel, or that seasonal climate caused the frequency redistribution. Shared climate is exact only in the fixed smoothed observed three-dimensional marginal, not matching all climate, available environments, phenology, pollination or source ancestry. Keep original PR216 local uncertainty, PR224/227 support failures, PR218 common-mass/availability/marked transfer results, PR234 calibration, PR239/240 and all adverse outcomes. No further outcome filtering or new model launch in this verification turn. No manuscript, figures, original estimators, or main changes.
