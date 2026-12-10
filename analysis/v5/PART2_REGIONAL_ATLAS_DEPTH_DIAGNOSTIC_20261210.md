# Regional atlas: aggregate sampling-depth diagnostic (2026-12-10)
Companion to cross-introduced distribution resemblance PR220. No new protected source access, model selection or ecological significance test.
## Source
PR218 run 48447547976 SUCCESS, artifact 16354909785; actual local ZIP SHA256 009e226a9260a428c5bc839fcc6faf87b166f65c3c39a2026a277fbbf75fde87, seven entries CRC pass. 421 unique regional rows, 501 unique support rows, 28 correlation rows. Every regional key matches support and all seven count fields match; overlap+TV identity max 2.22e-16. All original estimates retained. 
## Unconditional whole-range comparisons (not core95 groups)
Full native to full introduced KDE density overlap under cell_observer/record weights: CA .913161/.955597; CV .934481/.937188. Cell_observer native SD units: CA shifts mean chroma/angle/outline +.039416/+.036056/-.074643, SD -.092939/-.081115/-.074153; CV means +.135437/+.014508/-.044331, SD +.045889/+.002841/-.022581. Descriptive, no sampling intervals or population/selection claim. 
## Fixed diagnostic
On TDWG3 scale and support=all, identical regional rows, separately by species and original weight; Spearman correlations of TV with observers and occupied cells. For each preexisting annual_W1, flowering_W1, nearest_native_km column, rank both variables then residualize both against intercept and ranks of observers/cells, then optionally add fixed parent_TDWG1 indicators. Pearson correlation of residuals; a descriptive partial-rank diagnostic, not a fitted spatial independence or causal model. No new P values or threshold selection. Sample depth may be a geographic correlate as well as a source of density estimator bias; cannot attribute the whole change to bias.
| species | weight | regions | rho TV-observers | rho TV-cells | metric | raw | depth-adjusted | depth+parent-adjusted |
|---|---|---:|---:|---:|---|---:|---:|---:|
| CA | cell_observer | 51 | -.896084 | -.645518 | annual | .568326 | .021016 | .005406 |
| CA | cell_observer | 51 | -.896084 | -.645518 | flowering | .390498 | .185587 | .194881 |
| CA | cell_observer | 51 | -.896084 | -.645518 | geography | .009050 | -.065115 | -.069389 |
| CA | record | 51 | -.936537 | -.612368 | annual | .261448 | .043096 | .026558 |
| CA | record | 51 | -.936537 | -.612368 | flowering | .177647 | .003967 | -.083427 |
| CA | record | 51 | -.936537 | -.612368 | geography | -.032760 | -.269792 | -.213488 |
| CV | cell_observer | 76 | -.743795 | -.644585 | annual | .278688 | -.148679 | -.015627 |
| CV | cell_observer | 76 | -.743795 | -.644585 | flowering | .325085 | .167022 | .145899 |
| CV | cell_observer | 76 | -.743795 | -.644585 | geography | -.193219 | -.162494 | -.132863 |
| CV | record | 76 | -.812698 | -.613507 | annual | .128859 | -.391673 | -.265443 |
| CV | record | 76 | -.812698 | -.613507 | flowering | .251183 | .027103 | .022944 |
| CV | record | 76 | -.812698 | -.613507 | geography | -.232563 | -.301990 | -.238796 |

Raw annual and flowering correlations do not establish climate-associated convergence. Strong sampling-depth association and weighting sensitivity; annual positive signal not robust to this diagnostic. Do not select flowering as a rescue. Current fixed PR220 split-observer signed-kernel dyadic association is a distinct, more direct test, not a guaranteed remedy for every sampling bias. Wait for actual support and coefficients before interpreting it. R3/R4 unchanged; no re-fit of original atlas, manuscript or main edits.
