# Direct Gaussian trait hypervolume inference — verified 2026-12-01

## Provenance and audit
Both 3D trait jobs of [run 46613371351](https://github.com/zuizui0223/azami/actions/runs/46613371351) (source b829b6eb2b81281ab08db38727070b6d044f0a7b) completed successfully. Downloaded ZIP SHA256 matched GitHub digests:
- CA job 142524005765, artifact [15473340966](https://github.com/zuizui0223/azami/actions/runs/46613371351/artifacts/15473340966): ab8ce40dcebed09b68045602cfe88653ef33de82dd5a2f03984a9872b0ddb824. Original/novel cells 1366/30; blocks 24/9, none shared.
- CV job 142524005628, artifact [15473695626](https://github.com/zuizui0223/azami/actions/runs/46613371351/artifacts/15473695626): 3f251a8ef54a77db12b76807145281cd7aa904b6ad64e68c5eb22e9e8bfc82fc. Original/novel cells 1113/190; blocks 13/21, one shared.

Both ZIPs contain all six expected aggregate files. Independently verified 199 unique successful draws/species, all shared fractions in [0,1], 32 benchmark splits/species, all interval quantiles recalculated from successful draws and all point estimates matched to original.csv within 1e-10. Five reduced-budget replay estimates passed the frozen tolerances: geometric mean ratio relative to original 0.9751085 (CA), 0.9941416 (CV); maximum absolute overlap deviation 0.005402/0.004881. The original point estimate uses the unchanged 60,000-point target and 12,000-point set cap; bootstrap refits use the frozen reduced 30,000/6,000 budget and same h=.5, q=.95, native scale and Gaussian method. All results are aggregate; no geographic identifiers or raw cell data are included. The 199 draws per species are a finite Monte Carlo approximation; intervals are conditional on observed coverage, frozen novelty classification and standardisation, and block-resampling assumptions.

## Adopted results
See [six-row interval table](part2_direct_trait_hypervolume_intervals_20261201.csv), transcribed from the verified artifacts with their numeric precision.

| Species | Shared fraction (intersection / novel volume) | 97.5% percentile CI | Novel/native volume ratio (97.5% CI) | Jaccard (97.5% CI) |
|---|---:|---:|---:|---:|
| C. arvense | 98.31% | 93.39–99.14% | 0.335 (0.162–0.416) | 0.327 (0.159–0.391) |
| C. vulgare | 81.53% | 73.14–91.99% | 0.866 (0.549–1.061) | 0.609 (0.422–0.648) |

Both shared-fraction lower bounds exceed the predeclared 0.5 operational majority criterion, using 97.5% intervals across two species. This directly supports majority overlap of the estimated three-dimensional novel-climate trait space with contemporary native space. It is not a pooled-label overlap test, proof of distributional equality, a genetic standing-variation estimate, or evidence of selection. The CA full-sample ratio is below 1 but native vs novel sample counts are very unequal and equal-n sensitivity gives larger ratios; do not translate it into an evolutionary loss of trait diversity. CV ratio interval contains 1. No direct species contrast.

## Native-heldout benchmark (descriptive)
32 fixed splits: reference 256 native cells, geographically disjoint native-heldout versus equally sized novel samples (CA 30, CV 128).
- CA mean shared fraction 84.72% held-out native vs 95.66% novel; paired difference +10.94 percentage points; 29/32 positive; range -1.42 to +31.49 pp.
- CV 77.91% held-out native vs 75.84% novel; difference -2.07 pp; 12/32 positive; range -17.68 to +17.84 pp.
Repeated splits reuse cells and are not independent observations. These comparisons calibrate the magnitude, not a significance/equivalence test or a replacement for the original full-sample estimates. Different sample sizes/coverage and the distinct full-sample versus matched comparisons remain explicit.

The methodological basis is Chen, D., Laini, A., & Blonder, B. W. (2024), Statistical inference methods for n-dimensional hypervolumes: Applications to niches and functional diversity, Methods in Ecology and Evolution 15, 657–665, doi:10.1111/2041-210X.14310; this study adapts its resampling principle to whole geographical blocks. Nearest-neighbour rho remains supplementary; matched grid null results remain in SI.

## Remaining gate
CA raw 5D climate inference in run 46613371351 and CV original-budget climate retry [46616489843](https://github.com/zuizui0223/azami/actions/runs/46616489843) are not yet complete. Do not assign significance to raw climate volume ratios or transfer these trait intervals to the background-corrected climate estimates. No change to the original source or the historical frozen record.
