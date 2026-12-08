# V16.7 — exact expansion-score decomposition; original significance remains unresolved

Author emphasizes significance rather than number of candidate taxa or a different positive estimand. No new model fit specification, bandwidth, covariate, group-selection criterion, or search for favorable P. Reuse V16.6 endpoint-specific regional data, all 242 taxa, 24 exact draws, 499 shared 242-node multinomial taxon weights. Verify old-old pair sets identical to original 80 design in every draw. Partition the full normal equations into old-old, old-new and new-new taxon-pair mass, retaining the full within-draw normalizer. Compute the old-old reference with its own within-draw normalizer under the shared 242 weights. For each replicate, G_full*(beta_full-beta_old)=sum_g(C_g-G_g*beta_old). This is an exact additive score decomposition, not a causal attribution or a new primary estimator. The old-old reference interval is a shared-bootstrap diagnostic and differs from the archived 80-taxon independent bootstrap interval.

Executed: authenticated original 157822 rows and exact 7183 centers reproduced; all 15 V16.6 full-242 coefficients AND both limits replayed at 1e-10, all 15 old-80 point estimates replayed, additive identity verified across all coefficients and bootstrap replicates. All 90 decomposition rows retained. Point mean pair mass old-old 27.1594% (128.9167 pairs), old-new 50.5586% (239.625), new-new 22.2820% (105.4583). Thus expansion changes more than sample size: rare taxa jointly enter a substantial portion of equal-pair mass.

| Rain-angle quantity | Estimate | Conditional 95% interval |
|---|---:|---|
| Old-old reference, shared bootstrap | .033255 | [-.071984,.120691] |
| Full242 | .002478 | [-.133824,.135288] |
| Full minus old | -.030777 | [-.157259,.093377] |
| Old-old score / reweighting | .000271 | [-.001149,.002386] |
| Old-new score | -.012449 | [-.089851,.063559] |
| New-new score | -.018600 | [-.087323,.039128] |

BIO15/chroma full minus old +.051073 [-.106168,.265006], old-old +.000026, old-new +.024543, new-new +.026504. Every focal paired component interval includes zero. The additional pairs account algebraically for most point attenuation in rain/angle, not a statistically established difference or evidence that sparse taxa are erroneous. Do not remove those taxa merely to preserve significance. No new R1 fits. The original V14.3 result remains supported under its original estimand and exact historical inference; unified 242-taxon R1 among and R2 rain-angle remain OPEN. Do not substitute the all-region between-taxon association for original R2. No new image acquisition, Part II or main-manuscript change.

Executed aggregate-only archive azami_v167_pair_composition_diagnostic.zip, 11308 bytes, SHA256 cbe716734872a9b9b0968a16f316de4adf0dbed1f7dd00307794b089e3d91d8b. CRC verified, seven members: exact script, 90 coefficient/decomposition rows, 216 draw-support rows, mean support, receipt, README, original V16.6 reference. Requires authenticated private inputs and prior V16.6 dependencies; none exported.