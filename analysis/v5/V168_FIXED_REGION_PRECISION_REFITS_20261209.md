# V16.8 — fixed-region source precision refits (2026-12-09 JST)

## Design and replay

Keep the V16.6 target: all 242 candidate taxa, 7747 allocated regions, 7718 jointly usable regions, original five climate axes, historical numerical scales, 32.09923159127022-km Gaussian great-circle weighted medians, original 24 draws, point climate masks and pair eligibility. R1 retains joint-complete heads and R2 endpoint-specific eligible observations. No new precision weight, bandwidth, data exclusion, or change to ecological group/pair mass. For the uncertainty sensitivity, use 499 positive exponential source-record weights (seed 20261212), shared by observation identity across all overlapping neighborhoods and response representations, paired with the original 499 multinomial taxon draws (seed 20261112). Recompute climate and trait medians together on each eligible source. This is an empirical conditional sensitivity, not an identified error model or calibrated confidence coverage. It assumes independent record multipliers rather than correcting spatial/observer dependence. Point climate labels, group membership and draws fixed. R1 intervals concern the observed all-minus-analogue distance, not the original permutation-centered excess. Original R1 permutation P values unchanged and not re-estimated by this run.

Source authentication and synthetic median, singleton and signed-moment checks passed. All original 7183 centers and medians and 242-taxon expansion reproduced. All local medians reproduced exactly, 16 previous R1 observed points and all 15 R2 point estimates and interval limits replayed (max R2 error 8.33e-17). All 31 paired point values equal. Refit 4080 joint and 4102 per endpoint sampled regions; changed in at least one replicate 3702 joint, 3745 angle, 3777 chroma, 3763 outline.

## Precision-support audit (angle response)
| Quantity | Original80 | Added162 | All242 |
|---|---:|---:|---:|
| Allocated centers | 7183 | 564 | 7747 |
| Sampled centers | 3538 | 564 | 4102 |
| Singleton centers | 355 | 156 | 511 |
| Single-observer centers | 438 | 186 | 624 |
| Centers with Kish record count <5 | 2199 | 418 | 2617 |
| Median of taxon-specific median record Kish count | 11.7794 | 2.0000 | 4.1103 |
| Median of taxon-specific median observer Kish count | 5.8341 | 1.5380 | 2.6023 |

These are weight concentration measures, not counts of independent spatial samples. Added taxa frequently have limited support; 27.66% of their region centers have one observation, versus 4.94% in old80 (region-count denominator). A singleton bootstrap is degenerate, so its zero refit variance cannot imply known precision. Do not infer that sparse taxa are erroneous, or impose weights selected for significance. The joint row's trait-refit SD refers to the last column (outline); endpoint rows are response-specific.

## Results, all 242 candidate taxa

Point estimates unchanged; compare pointwise 95% conditional intervals. R1 values below are observed contrasts, not permutation-excess estimates.

| Endpoint | Point | Taxon-only interval | Taxon + record-refit interval | Interval width ratio |
|---|---:|---|---|---:|
| R1 within, fixed legacy labels, joint | .106800 | [.062759,.152454] | [.049902,.186535] | 1.5233 |
| R1 among, fixed legacy labels, joint | -.010746 | [-.085143,.055363] | [-.070043,.066039] | .9685 |
| R2 annual rain-angle | .002478 | [-.133824,.135288] | [-.202811,.191911] | 1.4668 |
| R2 BIO15-chroma | .201762 | [.039254,.362626] | [.011398,.363228] | 1.0880 |

The within-R1 joint and all three marginal contrasts remain positive under both fixed-label and reclassified common-group analyses. All among-R1 intervals span zero. BIO15-chroma retains positive pointwise interval under this additional uncertainty sensitivity. The original rain-angle signal is not restored; its interval becomes about 47% wider. The observed among-R1 interval need not widen in every nonlinear bootstrap. No claim of restored or newly lost permutation significance. All 62 interval rows, 31 paired perturbation rows, 31 interval comparisons and 12 support summaries retained. No new R3/R4 fits. This isolates uncertainty under fixed observed source support; it cannot correct unidentified measurement errors, sampling bias, camera geometry or geographic confounding. No additional precision-weight tuning or exclusion merely to recover the original result. A further precision model would require an outcome-independent reliability/coverage validation and honest identification of sparse regions; this run does not validate such a model.

## Reproducibility

Executed local aggregate-only ZIP azami_v168_regional_precision_refits.zip (56132 bytes; SHA256 483b4729edb987eec4896100ef067086f5f2bb04f938bef8fe789978f64c0dda), 19 members, CRC verified. Main script SHA256 53cbcaca7ecfa04bd3665f7cb08765c293d3f0d7cdb76aeb6a4d7997199855fc. Python 3.13.5, NumPy 2.3.5, pandas 2.2.3, SciPy 1.17.0, numba 0.65.1. Includes executed code, dependencies, aggregate outputs, original R1/R2 tables and receipt. Requires authenticated private workspace (not included). No source rows, private identifiers, coordinates or keys exported. V14.3 historical results and all candidate sensitivities retained, unified readiness OPEN, Part II/main manuscript unchanged.