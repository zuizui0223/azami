# Candidate contents and adopted interpretation

The ZIP is an internal candidate assembled from existing versioned outputs; it contains no raw observation records or image files. Some source code contains public example-photo references; permission/attribution and anonymity checks remain mandatory before release.

- `data/coverage.json`: historical complete-case roster, matched roster, invalid corrected outline count. No new eligibility.
- `data/variance.csv`: equal-taxon standardized within-taxon variance and deletion/resampling limits. Use comparison `axis_only_matched`, trait `joint3` for 63.0%; not the historical 70.5%.
- `data/native_map.csv`, `focal_range_cells_5deg.csv`, `focal_range_totals.csv`: coarse 5-degree display-cell counts and exact analysis totals. Display excludes cells with fewer than five records. This is not the 1-degree R2 analysis scale.
- `data/r1_axis_overlap.csv`, `r1_bins.csv`, `cross_continent.json`: adjusted overlap change in percentage points for 0–0.9 climate affinity; bins are descriptive means weighted by pair counts; cross-continent coefficient is standardized, not percentage points. Deletion intervals reflect the locked model.
- `data/r2_axis_only_pointwise_1deg.csv`: five predictors by three photographic traits, historical and matched arms. Adopt only `axis_only_matched` for v51; beta and SE standardized, lo/hi conditional pointwise limits, p two-sided; Holm over 15 tests. `r2_partial_bins.csv`, `r2_scales.json`, `r2_taxon_signs.csv` provide figure bin summaries, standardization and direction counts.
- `seed_audit/`: active SI sensitivity, 1,000 schedules on the same data. Sampling variation, not independent replication or population CI.
- `data/r3_summary.csv`: species-level native/introduced counts; normalized floral 3D and annual climate 5D overlaps; annual climate 3-PC overlap and Monte Carlo diagnostics. Legacy and exterior columns are retained in source tables only; the historical grid replay failed and exterior values are not adopted. `r3_holdouts.csv`: native geographic and equal-depth comparison references.
- `data/marginal_grids_*.npz`: normalized projected floral/climate cell-mass grids and axis coordinates; species index 0 CA, 1 CV. Marginal overlap is distinct from full-dimensional overlap.
- `evidence/`: botanical orientation comparison and F3/F5 receipts. F1 attribution receipt remains in the manuscript lock; it is not included in this ZIP because it contains photo identifiers.
- `code/`: selected exact sources at pinned commits, including workflow provenance. Do not use as a credential-free end-to-end environment until dependency closure and data access are verified.

The manuscript's three photographic traits are chroma (CIELAB C*), image-referenced angle (degrees), and projected major/perpendicular PCA coordinate-span ratio (dimensionless). They are not calibrated pigment concentrations, gravity-referenced attitudes or three-dimensional head shape.
