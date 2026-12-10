# Regional module variance checkpoint — 2026-12-10 JST
Author requests continued whole-head/module/isolated-distribution comparison. Reopened actual mounted aggregate /mnt/data/github-actions-artifact-16354909785.zip, independently calculated SHA256 009e226a9260a428c5bc839fcc6faf87b166f65c3c39a2026a277fbbf75fde87 (matches API), ZIP testzip passed, 421 regional rows/88 columns and 501 support rows. This is arithmetic on already completed atlas, not a new density or source refit. Read regional.csv all-support, all/north/south, both pre-fixed weights.

For each module variance ratio R_j=(introduced_sd_j/native_sd_j)^2. Whole trait covariance trace ratio R=sum(introduced_sd_j^2)/sum(native_sd_j^2). Signed allocation of change C_j=(introduced_sd_j^2-native_sd_j^2)/sum(native_sd_j^2); sum C_j=R-1, identity checked for all 12 rows. This is exact variance arithmetic, not TV Shapley allocation, adaptive or genetic variance, or within-cell variance.

| species | weight | scope | trace ratio | chroma variance ratio | angle ratio | outline ratio |
|---|---|---|---:|---:|---:|---:|
| CA | cell_observer | all | .838330 | .817589 | .845510 | .851582 |
| CA | cell_observer | north | .831162 | .816669 | .850570 | .824584 |
| CA | cell_observer | south | .925269 | .821841 | .770387 | 1.201215 |
| CA | record | all | .888907 | .880430 | .921554 | .864736 |
| CA | record | north | .888929 | .880458 | .920897 | .865433 |
| CA | record | south | .887195 | .877251 | .948535 | .835798 |
| CV | cell_observer | all | 1.017459 | 1.099310 | 1.005844 | .955468 |
| CV | cell_observer | north | 1.040467 | 1.164571 | .998841 | .969115 |
| CV | cell_observer | south | .925656 | .834354 | 1.029627 | .909011 |
| CV | record | all | 1.014517 | 1.064375 | .988459 | .990716 |
| CV | record | north | 1.031137 | 1.101880 | .994145 | .997385 |
| CV | record | south | .919495 | .844006 | .957888 | .956590 |

Cell-observer allocation of trace change relative to native, in order chroma/angle/outline: CA all -.059619/-.054488/-.047562; CA north -.059920/-.052704/-.056214; CA south -.058229/-.080984/+.064482; CV all +.031230/+.001944/-.015715; CV north +.051752/-.000386/-.010899; CV south -.052090/+.009855/-.032109. CA all three module variance ratios below 1 under both weights. CV south lower chroma and outline variance in both weights, angle ~native with opposite sign across weights; not uniform contraction. CA south apparent outline variance expansion reverses under record weighting. CV north expansion primarily chroma in both weights. Covariance correlations remain descriptive: absolute shifts across the six primary scope/species rows max .0755; record-weight max .0753. Do not infer preserved dependence from small pairwise correlation changes or label any ratio statistically supported. No sampling CIs or direct hemisphere/species contrasts. Current contemporary native distribution is not ancestral population; morphology from photographs is not calibrated phenotype or genotype. These patterns are compatible with multiple processes, not proof of founder effects.

Current run 48449297978 job 148821045287: completed projected-density/variance/observer synthetic gate, public source validation and protected source restoration; empirical six marginal KDEs and same-range isolation in progress; no aggregate artifact. Do not claim marginal TPD overlap or within-cell/isolation association results. Once complete, verify source and exact row/count support against whole atlas, run the already implemented aggregate-only join. No further workflow, no main/manuscript change.
