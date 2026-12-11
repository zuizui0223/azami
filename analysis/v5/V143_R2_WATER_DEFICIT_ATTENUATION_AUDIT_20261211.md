# PR268 aggregate attenuation audit while PR269 is executing (2026-12-11)

Actual local /mnt/data/part1-v143-r2-water-deficit-matched.zip SHA256 d321cdac01b5c6492b4ecad9c7387e05b7c5f3fd52c65033e573f5f841eb339a, all eight CRCs pass. Recomputed directly from coefficients.csv and paired_changes.csv for original_cells. No new ecological fit or window selection. Define signed attenuation a = beta6_BIO15 - beta7_BIO15 = -paired beta_change.

| grain | beta6 | beta7 | attenuation | conditional pointwise 95% | crossed pointwise 95% | point attenuation / beta6 |
|---|---:|---:|---:|---|---|---:|
| 1° | .188863724628 | .190344374392 | -.001480649764 | [-.003745174336,.000783874808] | [-.021662894162,.011888761920] | -.78397785% |
| 5° | .203924686368 | .200294659747 | .003630026621 | [-.005753477286,.013013530528] | [-.017662908243,.025792426349] | 1.78008199% |

Divide the upper crossed attenuation interval endpoint by the FIXED observed beta6: 6.294889% and 12.648016%; upper conditional equivalents .415048% and 6.381538%. These are scaled absolute coefficient-change interval endpoints, NOT confidence intervals for a random ratio, mediation proportions, or a priori equivalence tests. All paired intervals include zero. The D3 proxy therefore has little observed statistical attenuation of the regional BIO15–chroma association. No conclusion about true physiological drought.

Exact same-projection omitted-variable identity beta6-beta7=gamma*beta_D3. Recovered gamma vector from all three response fits; BIO15 gamma -.017253561765 and -.064134058271. For the current observed beta6 and fixed design to be entirely accounted for by D3 with beta7=0, the algebraic required beta_D3 would be -10.94636 and -3.17966, opposite to the proposed positive water-deficit association. This is a fixed-design counterfactual arithmetic diagnostic, not a biologically plausible slope estimate, uncertainty bound or causal test.

PR269 annual/seasonal component analysis remains a separate nested contrast; no outcomes from it asserted until the artifact is available. No changes to original adopted R2 or manuscript/main/Part II.
