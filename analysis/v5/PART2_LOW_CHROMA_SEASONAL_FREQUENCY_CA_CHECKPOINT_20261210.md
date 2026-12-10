# Fixed low-chroma seasonal frequency: CA checkpoint (2026-12-10)
Run [48502548334](https://github.com/zuizui0223/azami/actions/runs/48502548334). CA job149000183111 SUCCESS; actual aggregate ZIP16380349651 SHA256 98df6484d06df16bc0540a8f88006ead0390b1909f793a0aea12feeb0c21dff0 matches API; all five CRCs pass. Read 108 effects,54 frequency,4 fit,6 support rows, unique keys. All 45875 native and40577 introduced records, fixed raw native q20=13.601470947265623 (strict below), all 4 fits certified (max relative gradient6.18e-12), no missing two-way SE. Range difference identities <=3.56e-15, exact frequency identity <=1.62e-12. CV still running at this checkpoint; no inference of shared effect.

## Direct seasonal temperature association with low-chroma probability
Average marginal derivative in percentage points per S1 SD; conditional two-way pointwise 95% intervals:
| Weight | Native | Introduced | Introduced minus native |
|---|---:|---:|---:|
| observer | -9.870098 [-14.801661,-4.938535] | +.303208 [-3.067761,3.674178] | +10.173306 [4.180344,16.166269] |
| record | -9.939505 [-13.602057,-6.276954] | -1.978526 [-4.822089,.865037] | +7.960980 [3.301527,12.620432] |
Direct log-odds coefficient difference also positive in both weights (+.680854 [.293148,1.068561], +.508532 [.185657,.831407]); this matters because marginal derivatives average over differing covariate distributions. Thus the positive marginal difference is not solely an artifact of logistic baseline probability. Conditional temperature association is less negative in introduced observations; not an equivalence test, biological loss of sensitivity, historic before-after comparison or causal adaptation. Seasonal precipitation marginal differences unresolved; seasonal radiation difference negative under observer weights but record interval crosses zero. All endpoints retained; no multiplicity-adjusted inference.

## Does seasonal timing account for the pooled low-chroma frequency gap?
Percentage points, introduced minus native:
| Component | Observer | Record |
|---|---:|---:|
| observed low frequency | +.040048 [-1.912757,1.992854] | -1.019024 [-3.693950,1.655901] |
| uniform-month model reference | +7.644114 [-.603060,15.891287] | +1.869409 [-6.748987,10.487806] |
| calendar timing | -1.713886 [-18.262320,14.834548] | -3.786308 [-18.500004,10.927388] |
| seasonal climate timing | -5.890459 [-22.917669,11.136750] | +.897821 [-15.095294,16.890936] |
| residual | +.000280 | +.000053 |
All non-residual intervals include zero, climate-timing sign differs by weight. Pooled observed CA frequencies native/introduced18.6364/18.6764% observer and19.7341/18.7150% record; native-region-calibrated R4 contrast is a different estimand, not the pooled contrast. Do not claim universal depletion, causal explanation or an absence of seasonal association. Residual near zero is in-sample intercept calibration. Uniform month alternatives are mathematical reference, not observed flowering opportunities.

## Additional exact time-scale contrast audit on PR239
Reopened original CA/CV effect ZIPs and verified hashes/CRCs. The difference of seasonal-minus-annual radiation-angle coefficients between introduced and native ranges is negative in both species and both weights, with conditional two-way intervals excluding zero in three of four: CA observer -.786974 [-1.162566,-.411383], record -.763999 [-1.297002,-.230996]; CV observer -.584436 [-1.089119,-.079754], record -.497896 [-.996806,.001014]. All deletion signs negative; not the same as the shared direct seasonal slope contrast which passed all four gates. This supports a time-scale-dependent cross-sectional contrast candidate, not a uniform verified interaction. No new empirical fit in this audit; no Part I, main or manuscript edits. Finish the already running CV job before making a two-species low-tail conclusion; do not open further model/endpoint searches.