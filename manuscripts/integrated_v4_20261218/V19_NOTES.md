# Five annual climate variables in R3 and R4a

The v19 Word and PDF manuscripts supersede v18. Part I estimates are unchanged. Part II uses native-range standardization for each species, with all five annual variables and Gaussian bandwidth 0.5. The three monthly variables and the two-axis PCA-env core retain their separate roles.

## Reproduction

Use the [analysis snapshot](https://github.com/zuizui0223/azami/tree/c1b3048c78a9a89331f1f9fc604695e099c780b5) for the input modules and analysis/v5/azami_five_kde.py. The [workflow](https://github.com/zuizui0223/azami/blob/c1b3048c78a9a89331f1f9fc604695e099c780b5/.github/workflows/azami-five-kde.yml) specifies the input checks and execution environment. [Successful run](https://github.com/zuizui0223/azami/actions/runs/50451192517) produced artifact 17294977103.

## Reading the tables

- annual5_v19.csv contains the original summary.csv. Use rep = −1 for the combined estimate across 98,304 points. The three separate batches measure integration variability with fixed observations.
- R3 uses overlap on the raw rows. R4a uses mean, the average of introduced/native 95% volume ratios at the same supported floral points within each species across backgrounds. The pooled column instead uses one density per range across all observations. above and nodes give the number of ratios above one and the number evaluated. gain and loss separate points by the direction of change in floral density.
- pc_retention_v19.csv gives the fraction of native variance retained per variable by the first three PCs. Supplement S1 reports the previous three-PC analysis, including the 124 regional comparisons. Projection, scaling, integration and adjusted floral point selection differ between analyses.
