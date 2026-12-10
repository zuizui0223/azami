# Part II geographic hierarchy of occupied climate breadth — verified completion (2026-12-10 JST)

## Execution and independent arithmetic cross-check
Fixed design caca9cfd, code f983c04d, workflow 63550251. Run [48544703399](https://github.com/zuizui0223/azami/actions/runs/48544703399), job149145636985 SUCCESS. Actual downloaded ZIP16404293462 SHA256 d689d5ded5aa47eabf4cd5c30b51a7cb3de3394b58b73fe528037a9c378c9066 matched API; all four CRCs pass. COMPLETE,161089 observations,448 metrics/4032 states/16 D1 replays. Original PR251 ZIP16402494569 SHA256 678661afa97d0eae362dcc216ca4bb5e3afe7644c999cf33e0eb31c79cf42e94 reopened and CRC checked. All original 448 metric and4032 state keys uniquely joined; independent maximum replay differences7.91e-14 and1.15e-13. D1 16-row replay difference5.56e-16. Signed conditional component identity <=1.56e-15, state partition <=1.78e-15, whole breadth identity<=6.67e-14.

Parallel PR253, design8b119e88, implementation8a17ed84, workflow e43f0243, run48544724258 SUCCESS. Actual ZIP16405497682 SHA256 ee63265deb1fde4f6800965f58bc6884eb9d4532de7b1097a197b6ecca567423 and four CRCs checked. 384 metric/3584 state/16 D1 rows, same original source. All keys unique; independently reconstructed nested variance identities <=6.25e-14. Joined 864 trace state rows (27 joint states x32 conditions) to PR251, maximum state mass error1.12e-16 and breadth error3.38e-14. All32 common-phenotype and32 symmetric-within-phenotype trace rows replay PR251 at6.44e-15 and5.40e-15; all16 D1 rows numerically identical on audited columns. Independently matched the PR252 TDWG1/TDWG3 nested components to PR253 common-phenotype results across all32 whole-range comparison conditions: within TDWG3 = PR252 kernel+within-region record means, error1.37e-14; between TDWG1 error2.10e-15; between TDWG3 within TDWG1 = PR252 fine between minus coarse between, error1.80e-14; total error3.32e-14. Distinct implementations of related algebra on the SAME observations and fixed climate distribution. Not an independent biological replication or new fit.

## Main geographical result
Common phenotype weights (minimum of both hard 27-state margins, normalized), original annual PC3, two common-availability backgrounds, two full weights. Signed differences of observed climatic breadth, not causal effects. The within-TDWG3 term here includes the computational kernel; the next subsection separates it.

| Species | Background | Weight | Within TDWG3 | Among TDWG3 within TDWG1 | Among TDWG1 | Total conditional breadth difference |
|---|---|---|---:|---:|---:|---:|
|CA|200km|record|+.108694|+.833538|-.463476|+.478755|
|CA|200km|observer|-.267184|+.891496|-.363358|+.260955|
|CA|full WCVP|record|+.060432|+.604684|-.556898|+.108218|
|CA|full WCVP|observer|-.309571|+.606876|-.479129|-.181824|
|CV|200km|record|-.418612|+1.787931|+.235556|+1.604874|
|CV|200km|observer|-.586377|+1.733736|+.248748|+1.396107|
|CV|full WCVP|record|-.398188|+2.391417|+.151743|+2.144972|
|CV|full WCVP|observer|-.571552|+2.324767|+.200507|+1.953722|

The CV conditional breadth increment resides chiefly among finer botanical region climate centroids WITHIN the same broad TDWG1 categories, with a smaller positive broad-region component and negative weighted within-TDWG3 component after common availability. All four common-phenotype, unconditional and symmetric-within-phenotype trace comparisons show the same signs for CV. Not an estimate of change within the same geographic region, same population, individual or genotype. The regions have unequal area, source composition and sampling; all observations retained and relative weights may differ. CA has positive intermediate geographic component but negative broad-region component in all four common-phenotype specifications; overall breadth not consistently positive.

All27 CV joint phenotype states have a positive intermediate-region breadth difference in every adjusted background/weight condition (108/108 nested comparisons). Within-TDWG3 including kernel positive in 7/27 record and4/27 observer under each background; among-TDWG1 positive 25/27 record and26/27 observer for 200km,25/27 each for full WCVP. No multiplicity or biological independence claim. The average within-region contrast is negative, not a claim of local contraction in every region/state.

## Separate smoothing and original raw sensitivity
PR252 within-record climate kernel variance (deposition/filter/reweighting, not biology) changes +.039925 to+.044555 across CV joint adjusted comparisons. The within-TDWG3 variance of record-level conditional climate means changes -.630933 to-.438113; among-TDWG3 centroid variance changes +1.982484 to+2.543160. Across all seven original phenotype partitions and four adjustment/weight conditions, all28 CV within-region record-mean changes negative (-.733255 to-.438113), all28 among-region changes positive (+1.982484 to+2.599366); kernel changes +.039917 to+.044570. All28 coarse TDWG1 within-region record-mean changes positive (includes geographic variation among its TDWG3 children). Spatial scale matters; do not label TDWG1 an individual's local environment.

Raw CV common-state joint breadth differences (both background labels have same raw data):
| weight | within TDWG3 | among TDWG3 within TDWG1 | among TDWG1 | total |
|---|---:|---:|---:|---:|
|record|+.344219|+2.502506|+.654405|+3.501131|
|observer|+.157044|+2.625232|+.672856|+3.455132|
All28 raw partition/settings show positive within-record-mean dispersion within TDWG3 and among-region dispersion; within-region sign flips after common availability. Thus stronger geographic differentiation is present before and after availability reweighting; local contraction is conditional on that adjustment and is NOT a universal observed result. The adjustment is to common whole-range climatic availability, not to identical region-specific accessibility. It retains partial mass (~32–35% native,~59–61% introduced CV). It cannot identify actual physiological tolerance or within-region causal change.

## Climate-axis specificity
CV common-state adjusted total differences are PC1 negative (-.555602 to-.294763), PC2 positive (+2.141995 to+2.966646), PC3 negative (-.452479 to-.266072). Intermediate-region PC2 centroid differences +2.051116 to+2.824657, dominate the arithmetic net increase, PC1 intermediate negative and PC3 intermediate small positive. In primary 200km record specification: PC2 within TDWG3 -.029531, intermediate +2.208213, broad +.138664, total +2.317346; PC1 total -.437023, PC3 -.275448. This is an axis-specific expansion of covariance, not widening along all environmental dimensions. Do not give PC2 a physical environmental interpretation without the exact species-native PCA loadings. No new axis selection or analysis to rescue favorable results.

## Support and interpretation
PR251 all hard state whole-range ESS8 passed, but smaller state-by-geographic groups can be thin. PR253 common-phenotype weighted mass in TDWG3 groups with observer ESS<8 for CV adjusted: native .1200–.1648 and introduced .0908–.0974. Some rare state-region allocations have all their mass in small groups. They were retained, not dropped. No sampling intervals. Native observer-split common-state adjusted total differences CV -.019720 to+.009518, intermediate region +.015809 to+.048137; repeatability context, not geography-matched ecological controls.

Scientific conclusion: the strongest evidence now distinguishes a broad occupied climatic distribution of each fixed measured phenotype (PR251) from the geographic organisation of that distribution (PR252/253). CV's whole-range breadth difference does not require broadening within each botanical region: between-region climatic centroid differentiation is the stable positive component. This is consistent with geographically structured realised occupancy within a shared floral repertoire, NOT proof of adaptation, a fundamental niche, increased tolerance of individuals, local selection, distinct ancestry, or a general law across species. Earlier PR250 phenotype-frequency versus conditional-kernel partition remains valid. PR241/243/248 seasonal low-tail localisation and PR249 uncertain source mixture remain distinct descriptive findings. Do not launch another nearly identical geographic decomposition. Original Part I, main, manuscript, figures and primary estimators unchanged.
