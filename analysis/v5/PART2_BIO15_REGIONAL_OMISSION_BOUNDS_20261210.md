# Part II — all-region omission bounds for occupied BIO15 breadth

Retrospective exact reaggregation and conservative moment bounds, completed using actual PR256 ZIP16418425188 (SHA256 58be8e243b1f3bb63f4f3ce0ed47e3945ba7c00e0c12cdd6707296a87de28ed9). All six CRCs pass; receipt COMPLETE,161089 original observations,1984 direction and13280 regional rows. Local script audit_bio15_regional_omissions.py SHA256 ed6244b41f7fa826e4f22de9789d51724b047a0accd4d8a9f6b13a7cdb93bca8, exact executed Git blob a3ba15bf5ea865c37333647079b2d23a45f10029, committed 9de00c2f. 300 synthetic trials check inclusion of exact retained mean and variance; 2160 omission rows and32 summary rows, unique keys; original regional-to-summary replay max7.1055e-15. This is a new aggregate calculation, not another raw fit or independent biological replication.

## Estimand and bounds
Use the original unconditional distribution (not common-phenotype state-specific thresholds) for each species/background/weight/adjustment, both BIO15 and RSDS. Keep the native reference and the original PC3-derived availability weights fixed. Delete each published target TDWG3 group in turn, including pooled sparse remainder as one group; renormalize remaining masses. No small-area disaggregation or inferred private observations. Tail mass at the original native unconditional q05 and q95 thresholds is exactly additive; calculate retained probabilities by dividing retained tail mass by remaining total mass.

For Y=X-c, c original native unconditional mean, original target mean relative to c is mu. Let p be omitted mass, A- and A+ its contributions to E[min(Y,0)^2], E[max(Y,0)^2]. From Cauchy-Schwarz its signed first-moment contribution lies within [-sqrt(p A-),sqrt(p A+)]. Thus the remaining conditional mean lies in [(mu-sqrt(p A+))/(1-p),(mu+sqrt(p A-))/(1-p)], intersected with the corresponding signed-square bounds from the remaining mass. The remaining second moment about c is exactly known from sums of retained anchor moments divided by retained mass. Subtract the maximum/minimum squared admissible mean to bound the variance about the NEW retained mean. These are conservative algebraic outer bounds, not sampling confidence intervals, not exact retained geographic component variances, and not a re-estimation of D1 after exclusion. They do not require assuming a normal distribution or guessing region centroids.

## Results: common-availability BIO15, unconditional original coordinates
All54 exported groups per CA specification,81 per CV; no selection of regions by outcome. Each group omitted separately; all four fixed background/weight specifications:

| species / setting | both tails increase / omissions | variance lower bound above native / omissions | min low-tail delta | min high-tail delta | min variance delta lower |
|---|---:|---:|---:|---:|---:|
| CA 200km record |54/54|54/54|.054751|.175367|1.542190|
| CA 200km observer |54/54|54/54|.045779|.180820|1.516474|
| CA full record |54/54|54/54|.069195|.178959|1.467844|
| CA full observer |54/54|54/54|.055900|.177159|1.435867|
| CV 200km record |81/81|81/81|.226477|.079145|1.825267|
| CV 200km observer |81/81|81/81|.218008|.078287|1.823473|
| CV full record |81/81|81/81|.211709|.081495|1.879296|
| CV full observer |81/81|81/81|.204606|.082736|1.877236|

The same direction holds in all raw BIO15 group omissions, although raw duplicate background labels reuse the same observations. The smallest raw variance delta lower bounds CA+.922759, CV+.448282. All 32 summary rows (including RSDS) retained. Counts are nested sensitivities, not independent significance tests. California is the weakest variance-lower-bound omission in all four CV adjusted settings, Oregon/Alberta in CA.

| CV setting | omitted CAL mass | retained low tail | retained high tail | retained variance bound | native variance |
|---|---:|---:|---:|---:|---:|
| 200km record |.126374|.394501|.128509|[3.062359,3.282688]|1.237092|
| 200km observer |.117814|.368905|.127807|[3.057654,3.247958]|1.234181|
| full record |.152711|.391391|.131331|[3.085646,3.322559]|1.206350|
| full observer |.142855|.364638|.132028|[3.079265,3.295864]|1.202029|

The original high-side squared variance contribution was concentrated in California; nevertheless two-sided unconditional tail mass and a positive minimum possible retained total variance difference persist even after removing California at fixed weights. This does not show the original intermediate- or broad-region components survive recalculation, does not establish non-North-American replication, and does not eliminate multi-region source/availability/measurement effects. Original background correction retains partial climate mass and is only in PC3. Need a genuinely common absolute climate coordinate to estimate P(floral phenotype|BIO15); state-specific native tail thresholds in PR256 do not identify that conditional relationship. No new causal, ancestry or tolerance claims, no change to Part I/main/manuscript or original estimators.

Reproduce: python analysis/v5/audit_bio15_regional_omissions.py PR256.zip --out OUTPUT_DIR. Outputs omissions.csv, summary.csv and receipt.json.
