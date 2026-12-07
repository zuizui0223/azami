# Part II native-only climatic-context comparison — verified 2026-12-04

Run [47235853757](https://github.com/zuizui0223/azami/actions/runs/47235853757), source commit c102cdb6140ccd03e16301ac20b4238e1b4f3104, job 144714639942: success, all steps completed. Aggregate artifact 15787898385, 98484 bytes, SHA256 bcef1c254fdacfdd03cbdd0a2f0d4f61055ee86ac3c6e061fbcbbd4d77530ce6. Downloaded archive hash/CRC verified; receipt NATIVE_PERIPHERAL_COMPARISON_COMPLETE. Independently checked unique row keys, counts (4 cohorts, 24 coefficients, 12 trait tests, 24 distributions, 909 curves), Holm24/Holm12 recalculations, cohort arithmetic, central-80% widths and all fitted curve identities exp(b*z+c*z^2). This is aggregate validation, not an independent refit or new biological replication.

## Cohort and primary/sensitivity distinction

| Species | Definition | Core/peripheral classified cells | Matched pairs | Regions | Core/peripheral matched observations |
|---|---|---:|---:|---:|---:|
| CA | Native PCA-env core95 | 1357/8 | 7 | 6 | 68/12 |
| CV | Native PCA-env core95 | 1056/50 | 50 | 11 | 198/92 |
| CA | Leave-region-out Gaussian low5 | 1195/171 | 106 | 14 | 2069/572 |
| CV | Leave-region-out Gaussian low5 | 974/139 | 123 | 10 | 2078/964 |

Primary CA fails the fixed 25-pair/8-region support gate: no coefficient or score test estimated; P=1 is bookkeeping for Holm, not evidence of no association. Native PCA-env 95% probability-content core and heldout five-dimensional empirical low-density percentile are distinct definitions; latter is sensitivity, not a replacement chosen from results.

## All traits, same native scales

Entries b/c are linear and quadratic log-relative-frequency coefficients; last column is two-term partial-null regional score Holm12. Individual terms Holm24; all estimates exploratory.

| Species | Definition | Trait | b | c | c Holm24 | trait Holm12 |
|---|---|---|---:|---:|---:|---:|
| CA | PCA core95 | chroma | NA | NA | NA | NA |
| CA | PCA core95 | angle | NA | NA | NA | NA |
| CA | PCA core95 | outline | NA | NA | NA | NA |
| CV | PCA core95 | chroma | .279999 | -.084409 | 1 | 1 |
| CV | PCA core95 | angle | .437441 | -.272754 | 1 | 1 |
| CV | PCA core95 | outline | -.675172 | .080573 | 1 | 1 |
| CA | heldout low5 | chroma | .295279 | -.016027 | 1 | .331665 |
| CA | heldout low5 | angle | .225492 | -.338338 | 1 | 1 |
| CA | heldout low5 | outline | .210596 | -.002741 | 1 | 1 |
| CV | heldout low5 | chroma | .104071 | -.204902 | .046875 | .257812 |
| CV | heldout low5 | angle | .063665 | -.034742 | 1 | 1 |
| CV | heldout low5 | outline | -.016316 | -.100304 | 1 | 1 |

No trait-block test passes Holm12. Only CV heldout chroma quadratic term passes its separate Holm24 family (raw P=.001953; pointwise 95% interval -.352017 to -.057787). Its linear term Holm24=1, interval -.133326 to .341468. CV primary chroma c=-.084409, interval -.494480 to .325662; its curve has zero of 101 grid points meeting the fixed local support criterion, despite a fitted coefficient. Do not display it as a locally supported primary curve. CV heldout chroma has 101/101 supported points; matched marginal central-80% chroma width 39.094→32.548 C*, native lower-tail proportion 20.29→16.19% and upper-tail 21.88→16.54% (descriptive, not new tests). Negative curvature indicates middle values relatively represented versus tails, not absolute fitness or proof of stabilizing selection. CA heldout angle negative curvature and all remaining shapes not supported after adjustment.

## Implication for the narrative

Result 3 unchanged: climatic extent can increase without wholesale replacement of contemporary trait repertoire. Result 4 original introduced comparison remains the main ecological test. CV novel/analogous core95 chroma b=.456362, c=-.165495 (Holm24=.026367); separate trait-block Holm12=.017578, historical omnibus gate failed and alternate definition unsupported. Both-inside descriptive curve c=-.209025 persists. The new native-heldout CV curve b=.104071, c=-.204902 is also concave; its stationary point is near the native median (~32.90 C*) while the original introduced core95 curve's stationary point is farther toward high chroma (~48.97 C*). These are modeled descriptive extrema, not selection optima, and native sensitivity vs introduced core95 uses differing definitions. No direct contrast or demonstrated change in optimum; primary native test did not support the pattern. Keep native-only analysis as spatial baseline/conditional exploratory sensitivity, not a new core confirmed finding. No claim of general maintenance, selection regime, ancestry, preferential standing-variation use, or temporal change. The historical range-matched U-like curvature c=+.141659 (Holm12=.747867) remains SI only. No new testing based on the native outcome.

Figure option: display actual supported native-heldout curve alongside original introduced curve with separate labels, reference scales and uncertainty, not an inferred trajectory; primary native curve unavailable locally and all six trait results retained in table. Do not present two curves from differing definitions as formal same-design replication. Main manuscript, figures, poster, slides, main and PR #178 unchanged. See [narrative decision](PART2_NATIVE_TO_NOVEL_NARRATIVE_20261204.md) and [fixed design](PART2_NATIVE_PERIPHERAL_DESIGN_20261204.md).
