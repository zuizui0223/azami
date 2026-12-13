# Reciprocal-transplant-inspired observational comparison (2026-12-13)

Author framing: biological introductions as a worldwide comparative system inspired by reciprocal transplants. Not a transplant experiment, not identified source genotypes, not fitness or a causal invasion effect. Kawecki & Ebert (2004), https://doi.org/10.1111/j.1461-0248.2004.00684.x; Blanquart et al. (2013), https://doi.org/10.1111/ele.12150; Colautti & Lau (2015), https://doi.org/10.1111/mec.13162. 

## Executed aggregate-only re-expression
All six original PR303 reciprocal artifacts 16651921414/16651896340/16651731434/16651607305/16651298274/16651237199 independently re-opened; SHA256 matches original published digests, all ZIP CRCs pass. Read predictions.csv from each, restrict to bilateral_supported and same_RF/other_RF. All 36 species x method x tail endpoint matrices: NN=native target/same_RF, NI=introduced target/other_RF, IN=native target/other_RF, II=introduced target/same_RF. Each arm uses identical targets for the two model origins. First index is model training range, second index is target range. O_N and O_I are observed frequencies. Descriptive symmetric decomposition (units proportions):
- E=((NI-NN)+(II-IN))/2: change in target environment/record/weight/fold composition, averaged across source models.
- R=((IN-NN)+(II-NI))/2: model-training-range difference averaged across the two target distributions; includes baseline frequencies and conditional structure.
- U=(O_I-O_N)-(II-NN): difference of diagonal calibration residuals.
- J=II-IN-NI+NN: difference of predicted target-range contrasts (model x target interaction, not a G x E estimate).
- exact O_I-O_N=E+R+U in all 36 matrices (absolute error <1e-12).
Local generated CSV azami_reciprocal_transplant_analogue.csv SHA256 5ca7998720fa4d22fe3b87e724948c35058bc3070f2ff6a98f7ab79f6d2f2fe2, 36 rows. No new empirical fits or interval calculation.

CV observer-weight, high-chroma: NN .239635 NI .228907 IN .241169 II .302779, O_N .238250 O_I .319035. Low-chroma NN .174790 NI .152673 IN .188475 II .130982, O_N .157808 O_I .121017.

Observed difference / target composition E / training-range model R / residual U / interaction J (percentage points):
| CV endpoint | method | observed | E | R | U | J |
|---|---|---:|---:|---:|---:|---:|
| high chroma | record | +9.255 | +2.569 | +5.269 | +1.417 | +7.045 |
| high chroma | observer | +8.079 | +2.544 | +3.770 | +1.764 | +7.234 |
| high chroma | equal_depth | +8.097 | +1.924 | +3.886 | +2.286 | +5.470 |
| low chroma | record | -5.265 | -4.274 | -0.621 | -0.371 | -3.949 |
| low chroma | observer | -3.679 | -3.980 | -0.400 | +0.702 | -3.538 |
| low chroma | equal_depth | -4.497 | -3.716 | -0.674 | -0.108 | -1.902 |

E and R are descriptive prediction contrasts, not biological or causal contributions. In particular E includes differing geographic/observer and crossfit-fold mixtures; R may include source structure, measurement, sampling or baseline frequency differences. Equal-depth has different supported target roster. Prior PR303 paired Brier contrasts provide uncertainty on other-vs-same comparisons, not on these new decomposition terms. CV high-tail same RF over prior-adjusted other RF positive pointwise intervals in both directions, all 3 methods; chiefly climate interior, exterior uncertain. No independent biological replication or multiplicity-adjusted inference. 

## Proposed next ecological design (not executed)
Use the pre-existing disjunct distribution geometry and fixed region roster as geographically replicated units, not pool all native and introduced into two pseudo-populations. Compare native-native, native-introduced, introduced-introduced transfers and same-region heldout controls at equal donor depth, both-direction common climate/season support, and identical target environments within each paired comparison. Calibrate cross-range transfer penalty against within-native ordinary geographic turnover and introduced-introduced turnover. Leave whole destination regions out; region-level uncertainty, record- and observer-balanced weights, all endpoints. Do not treat disjunct components as genetically verified populations or independent introduction events; actual source histories remain unresolved. Any new regional model must be separately frozen and should not be a new predictor search. Common-garden/contained reciprocal experiments, genetic origin reconstruction and fitness data are required for adaptation claims. Main and manuscript unchanged.
