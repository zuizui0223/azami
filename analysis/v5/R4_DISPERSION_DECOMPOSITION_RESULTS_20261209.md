# R4 — verified distribution-shape decomposition, 2026-12-09

## Execution and audit

[Run 48306534741](https://github.com/zuizui0223/azami/actions/runs/48306534741), job 148312276064, head e8a4fa7bc7d4a29af4a257fc83c52dc1647106cc: SUCCESS (all steps). Artifact 16285483977, 25,695 bytes; independently downloaded, SHA256 490948ca1f42fe450146588c7883d90278711750fc153610c9b29f0310ee9b77 matches API, ZIP CRC pass, receipt COMPLETE. Source-free identities, authenticated restoration and all 144 archived marginal replay values passed. Independent aggregate inspection: 12 support, 432 moment, 216 tail component rows, unique keys; maximum absolute residual across frequency sums, variance partition, second moment/mean/variance identity and bin product decomposition <7e-16. No intervals below fixed support gates and no missing point tail components. Conditional 399 spatial-block bootstrap, not a raw independent refit or simultaneous inference.

## Main result: CV color-specific asymmetric frequency redistribution

All effects are novel minus analogous, in the native species-specific SD units for means and squared SD units for variance/moments; frequency in probability units. Pair and broad local stratum estimands are complementary, not independent replications. Equal class-group weights:

| CV | 31 paired class-cells / 16 blocks (9631 records) | 21 local strata / 19 blocks (16889 records) |
|---|---|---|
| Mean chroma | -.023180 [-.207104,.146903] | -.004711 [-.134398,.132057] |
| Average local SD | -.095892 [-.192885,.027475] | -.060059 [-.167794,.032414] |
| Within-group variance | -.237675 [-.457555,-.034195] | -.146209 [-.347734,.019057] |
| Between-group variance | -.091972 [-.249672,.074168] | -.009457 [-.048836,.032511] |
| Total variance | 1.121194 -> .791547; -.329647 [-.626470,-.090168] | 1.000867 -> .845201; -.155666 [-.356250,.010405] |
| Low frequency | -.086286 [-.145166,-.045976] | -.051847 [-.096978,-.021010] |
| Middle frequency | +.145508 [.042355,.289702] | +.055783 [.004303,.117775] |
| High frequency | -.059222 [-.189746,.041862] | -.003936 [-.065152,.057046] |

Observer-balanced variance differences: pairs -.341154 [-.632233,-.103248], within -.254590 [-.483021,-.041712], between -.086564 [-.239004,.073791]; local -.172383 [-.389398,.008749], within -.156762 [-.357452,.010917], between -.015620 [-.053241,.018065]. Relative total variance changes -29.40/-29.86% pairs and -15.55/-16.70% local (equal/observer). Variance and average local SD are different estimands, so their intervals need not agree. Local variance intervals include zero; cannot claim universally reduced dispersion. Some class-groups have ESS=1; empirical within-group variance depends on sampling, not corrected biological variance.

### Why the low tail contributes less to squared deviation from native mean

Exact identity, bin contribution = probability * conditional mean squared native-standardized value. Symmetric arithmetic decomposition into change in bin probability vs change in conditional squared deviation; not genetic, fitness or causal decomposition.

| CV low tail | Total change | Frequency component (95% pointwise) | Conditional magnitude component (95% pointwise) |
|---|---:|---|---|
| Pairs equal | -.144196 | -.140314 [-.232212,-.074389] | -.003882 [-.040504,.026585] |
| Pairs observer | -.160693 | -.160823 [-.244708,-.096151] | +.000130 [-.030879,.030267] |
| Local equal | -.087727 | -.083974 [-.159313,-.032485] | -.003753 [-.027287,.019059] |
| Local observer | -.108547 | -.105473 [-.192298,-.040923] | -.003074 [-.031452,.024323] |

Thus the estimated change in the **low-tail contribution** is predominantly associated with the change in its relative frequency, not evidence for a change in the magnitude within that tail. Not a percentage of overall variance caused by selection. The conditional magnitude intervals do not establish equivalence. High-tail frequency and magnitude components individually uncertain in all four CV comparisons, although estimates for high-tail squared contribution are negative. This supports a low-tail deficit more consistently than symmetric contraction or uniform increase in chroma. Central enrichment does not mean low-color individuals disappeared or changed phenotype: photos are cross-sectional.

## All traits, both species — keep adverse and unsupported results

Total-variance differences (native-standardized squared units). Each entry equal group / observer-balanced. Intervals printed for supported cases below. Native and CA paired scopes fail fixed support; no intervals assigned.

| Species and scope | Chroma | Angle | Outline |
|---|---:|---:|---:|
| CA native pairs (20/11 blocks) | +.101714 / +.212949 | -.039844 / -.103568 | -.102845 / -.141501 |
| CA introduced pairs (20/10) | +.000047 / -.001272 | +.014995 / +.005786 | -.016623 / -.067977 |
| CA introduced local (13/11) | +.283276 / +.240526 | -.032434 / -.091450 | -.010709 / -.092704 |
| CV native pairs (18/7) | +.308648 / +.225140 | +.080998 / -.004912 | +.334042 / +.294226 |
| CV introduced pairs (31/16) | -.329647 / -.341154 | -.044771 / -.081896 | +.282543 / +.231626 |
| CV introduced local (21/19) | -.155666 / -.172383 | -.020600 / -.057713 | +.156957 / +.115942 |

CV outline variance increases 38.68/30.95% in pairs (pointwise intervals [.072584,.595786]/[.011476,.521708]) and 20.72/15.22% in local strata ([-.016794,.346286]/[-.057149,.308303]); local uncertainty includes zero. Between-group outline variance increases in pairs +.104561 [.018922,.219319]/+.099053 [.010686,.219910], within-group observer interval crosses zero. Angle variance intervals all cross zero. This is an exploratory contrast between trait-specific patterns; no direct test of chroma versus outline effect differences, and projected outline is measurement/viewpoint sensitive. Do not infer independent trait selection, integration changes or generalized morphological diversification.

CA local color variance intervals [-.145615,1.169548]/[-.182954,1.132313] wide; total-variance contraction not supported. Low color frequency difference -.005762/-.006383, both intervals cross zero; high-tail squared contribution positive but uncertain. CA local outline observer-weighted total variance -.092704 [-.187706,-.000916], ordinary [-.133274,.132577]; not robust to weighting. CA outline low-tail conditional magnitude is negative in both weights, a secondary exploratory endpoint among many. No direct species comparison established. CV native paired positive total variance, dominated by between-group difference, is descriptive only; PR179 alternative heldout low5 result measures different support/estimand. PR213 failed same-climate directional matching unchanged. Do not claim that native periphery is different from introduced on this basis.

## Interpretation and stopping point

- R3 original R hypervolume remains the reporting anchor; later observation-level KDE/TPD is sensitivity. R4 strongest narrower claim: CV local relative low-color deficit and middle enrichment, without a clear mean shift; additional paired-support color dispersion contraction and opposite outline pattern are descriptive sensitivities. Not evidence of a shared selection mode across traits/species.
- The decomposition localizes the observed low-tail deficit to frequency rather than within-tail squared magnitude. It does **not** distinguish mortality, plasticity, founder composition, phenology, observation eligibility or photographic error. Low/high class definitions are fixed native quantiles, not genotypes. Negative curvature is compatible with a stabilizing-selection-like pattern but not selection coefficients. Preserve all prior omnibus, alternate-definition, native transfer and observer prediction failures.
- New 432 moments and 216 components are descriptive, conditional pointwise intervals, no new P values or multiplicity-adjusted confirmation. Do not select endpoints or alter matching/thresholds again to obtain significance. Same source observations recur. Need independent measurement validity, known origins, longitudinal/common garden/reciprocal environment and reproductive performance for causal mechanisms. No main/manuscript change or additional empirical run. Aggregate artifact expires 2027-01-08; original outputs should be retained with repository evidence archive.
