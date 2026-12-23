# GEB v41 data and code release candidate (internal preparation)
Baseline: main merge 684687e8f4a698d596ef8aaced2977579072408f (2026-12-23).
No manuscript estimates are changed. No repository or external archive publication is made.

## One reproducibility workflow
The workflow separates public-candidate aggregate verification from controlled raw-data replay. It has read-only repository permissions. All paths uploaded by the protected jobs are explicitly selected aggregate outputs, never the decrypted observations, individual records, precise coordinates, image files, or credentials.
The numerical bundle uses 19 hash-checked existing files; it is not a substitute for analysis-ready data. Build using Python 3.12 and run:
```
python build_aggregate_candidate.py --repo /path/to/checkout --output GEB_v41_aggregates.zip
unzip GEB_v41_aggregates.zip -d candidate
python candidate/validate_aggregates.py
```
The separate code candidate contains exact pinned entrypoints, statically imported analysis modules, and frozen R2 covariance table with hashes. Runtime dynamic imports and source metadata still require the original checkout; code archive is not yet a standalone offline reproduction package.

| Scope | Reproduction path | Evidence/gap |
|---|---|---|
| Fig. 1, measurement | Counts, coarse display maps, available photo robustness and botanical aggregates | Photo extraction from original images, weights and image rights not independently replayed; map cells are for display, not the 1-degree R2 grid |
| R1 / Fig. 2 | Original authenticated S1 table and focused variance/among/within replay; separate cross-continent run | Frozen estimates compared; full per-pair hexagon plotting input still needs an approved derived export |
| R2 / Fig. 3 | Original S1, 1-degree and 5-degree frozen regional covariance projection; focal partial residuals replay | Recomputes coefficients/intervals with frozen covariance; not independent covariance refit |
| R3 / Fig. 4 | Authenticated S2 source, original CHELSA rasters, 3D floral and 5D raw climate KDE, four quadrature estimates per species | Verifies against archived values; exports non-geographic density arrays for independent integration; native geographic holdout replay separate |
| SI | Archived tables, 15-test Holm adjustment, and native reference | Exterior 95% floral coverage and full technical/seasonal provenance remain to be checked |

## Before deposit
1. Check protected jobs and their output comparisons; distinguish a source access failure from numerical mismatch.
2. Prepare minimally sufficient derived records / cell and dyad inputs with documented schema; review coordinates, source identifiers, observer data, image license and source redistribution terms. Existing encrypted exact input route is for authorized authors, not anonymous reviewers.
3. Complete original image-pipeline configuration/weights and source citations; pin exact dependencies after successful jobs (workflow uses historical version ranges, not claimed exact lock).
4. Review code/aggregate archives and remove identities, unnecessary historical diagnostic columns and internal links from the anonymous review copy. Obtain approval, archive DOI and private reviewer link; then update data availability. No archive DOI or license asserted here.
