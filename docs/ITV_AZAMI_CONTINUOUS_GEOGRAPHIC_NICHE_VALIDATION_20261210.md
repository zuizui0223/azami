# Continuous trait-conditioned geographic niche — validated method (2026-12-10 JST)

Author requests continuous traits instead of predefined morph classes. Annual climate, equal record weights. Fixed design 4fd981a, implementation 9c0b23c, source-free workflow d9913e0. Run [48547908331](https://github.com/zuizui0223/azami/actions/runs/48547908331), job149156869440 SUCCESS, actual log receipt SYNTHETIC_VALIDATION_COMPLETE. Artifact16407410507 API digest sha256:2cfd077c7b233282ba31ec8fb10a27dcd934d0c5706a4af9d35506240eaedf02; output ZIP not independently reopened. No private source access, no new empirical continuous-geography result.

## Already verified empirical context (distinct estimands)

PR218 B continuous Gaussian trait-neighborhood variance analysis: 161089 records, annual PC3 raw coordinates, full record weight, h=.5, .25 trait-space quadrature. Successful run48467937775 job148884618780 logs and original results report:
|Species/range|Total climate trace|Within continuous phenotype-neighborhood|Between neighborhoods|
|---|---:|---:|---:|
|CA native|3.000000|2.984296|.015704|
|CA introduced|3.360817|3.351886|.008931|
|CV native|3.000000|2.982385|.017615|
|CV introduced|6.490887|6.455144|.035743|

PR252 and PR253 geographic partitions of fixed hard q20/q80 joint states completed successfully, runs48544703399 and48544724258; actual job logs read. Common phenotype weights, annual PC3 climate lattice and common background adjustment, full record weight, distinct from PR218 B raw coordinates and continuous neighborhoods:
|Species/background|Within-record climate smoothing delta|Within TDWG3 record-mean variance delta|Between TDWG3 within TDWG1 delta|Between TDWG1 delta|Total|
|---|---:|---:|---:|---:|---:|
|CA buffer200km|.062567|.046127|.833538|-.463476|.478755|
|CA full WCVP|.055166|.005266|.604684|-.556898|.108218|
|CV buffer200km|.042834|-.461446|1.787931|.235556|1.604874|
|CV full WCVP|.039925|-.438113|2.391417|.151743|2.144972|

This shows hard-state CV breadth increase arises arithmetically from differences in regional climate centroids, while within-TDWG3 record-mean dispersion declines. TDWG1 is a botanical broad-region category rather than literal continent identity; TDWG3 has unequal geographical extent. Do not infer that the continuous result necessarily has the same decomposition. No historical, causal, physiological or demographic claim.

## Implemented continuous method

analysis/v5/itv_azami_continuous_geographic_niche.py implements direct continuous KDE moment fields for chroma, angle, outline and all three jointly. Gaussian h=.5 native SD, .25 quadrature, full padded support, no hard morph classes. Accepts authorized in-memory native-standardized traits, record masses and climate first/second moments with nested geographical labels. Outputs per-point phenotype density, conditional climate covariance trace and its four geographic/kernel components; common continuous trait mass, weighted changes, and sign cross-tab of density increase/decrease vs breadth increase/decrease. Arithmetic includes all supported common mass without arbitrarily defined trait states. Numerical quadrature is not an ecological categorization. Climate moments can be raw coordinates or original authorized PR253 adjoint moments; these are separate estimands.

Source-free synthetic checks passed:
- exact pointwise comparison against explicit per-record kernel summation for all three continuous scalar projections and joint 3D trait coordinates;
- known geographic-only variance components [0,0,1,4,5] and exact change [0,0,3,12,15];
- known within-record climate smoothing variance .35 separated from regional dispersion;
- identical-arm comparison, row order invariance, normalization, common-mass identity, pointwise and integrated nesting;
- continuous density redistribution and climate-width change on two synthetic arms.

No data-fit or output curves for actual plants claimed. New empirical continuous-by-geography analysis needs the authenticated joint record-level inputs (or a sufficient continuous trait × region moment aggregate); the hard-state aggregate cannot reconstruct them. Prior separate v0.3 raw-source restoration HTTP403 remains an unresolved access event; no retry, permission change, alternate access or private-data export attempted. New code is ready for authorized in-memory execution, not an already launched empirical job. No main or manuscript changes.
