# Annual record-weight common-distance comparison — completed (2026-12-10 JST)

Author scope: annual climate, equal record weight, no observation-month or observer balancing, exploratory pattern first. Frozen matching design ce00abf, implementation 47d61cf, workflow dbc31cd. [Run 48526862938](https://github.com/zuizui0223/azami/actions/runs/48526862938), job 149083771857: synthetic max-cardinality/no-reuse/count-caliper tests, actual archive verification/matching and aggregate upload all succeeded. Original aggregate 16394273510 SHA256 20e7446658e9f0c3be7a52b6732579fb092c717f3b76b3e5f5a0adebc9b85c4c and CRCs verified in runner; COMPLETE receipt, 161089 source observations, 211 TDWG3 regional contrasts. New output artifact 16397335379, API-reported SHA256 8095e3386c66c021acec2e02a3d7aa70a6b945e3dce00e4973bcd0e02264fe0e, 13012 bytes; actual successful logs read, output ZIP not independently reopened this turn. All 104 matched-pair rows and 214 unmatched rows retained across the two fixed assignment specifications. No new raw-data fit.

## Climate-distance range restriction and matching

All distances are TV of the original 3D annual-climate or visible-floral-trait KDE. Compare Spearman rho between climate and trait distance, not correlation between original traits and individual climate variables.

|Species|Specification|Native n|Introduced n|Native rho|Introduced rho|Native minus introduced rho|
|---|---|---:|---:|---:|---:|---:|
|CA|All|45|51|.721871|.202896|.518975|
|CA|Common scalar interval|23|51|.425889|.202896|.222993|
|CA|Climate-only pairs|28|28|.588396|.265463|.322934|
|CA|Climate + record count pairs|23|23|.733202|.587945|.145257|
|CV|All|39|76|.509109|.117867|.391242|
|CV|Common scalar interval|32|66|.425953|.127941|.298012|
|CV|Climate-only pairs|30|30|.418465|.214238|.204227|
|CV|Climate + record count pairs|23|23|.452569|.027668|.424901|

Common scalar intervals CA [.712334,.986666], CV [.581878,.974818]. Restriction reduces the observed correlation contrast, but it remains positive in both species and both matched specifications. Common interval alone does not balance climate-distance distributions. Caliper matching can include comparisons just outside the interval; it uses all 211 available groups with per-pair maximum distance difference .05, not the common-interval subset.

|Species|Matching|Pairs|Mean absolute climate-TV difference|Mean climate-TV signed difference (intro-native)|Target record medians intro/native|Mean absolute log2 record ratio|Max absolute log2 record ratio|
|---|---|---:|---:|---:|---|---:|---:|
|CA|Climate only|28|.014282|+.006446|322.5/185|2.259486|6.266117|
|CA|Climate and count|23|.016679|+.001231|171/198|.432207|.928917|
|CV|Climate only|30|.015793|+.015343|485.5/251.5|2.201669|6.105385|
|CV|Climate and count|23|.021623|+.016489|238/251|.257954|.597035|

## Magnitude of phenotype displacement, not correlation

|Species|Matching|Native mean trait TV|Introduced mean trait TV|Paired mean intro-native|Paired median intro-native|Positive/negative pairs|
|---|---|---:|---:|---:|---:|---:|
|CA|Climate only|.170267|.127716|-.042551|-.025315|9/19|
|CA|Climate and count|.162721|.163944|+.001223|-.005299|9/14|
|CV|Climate only|.157092|.160666|+.003574|+.003898|17/13|
|CV|Climate and count|.154237|.171945|+.017708|+.026891|14/9|

Climate-only CA mean deficit of phenotype displacement does not persist on the fixed count-matched roster; CV has small positive mean contrasts under both match rules. Do not claim reduced absolute phenotype displacement, consistent convergence, or that record count is a proven cause of the prior contrast. Matching changes the roster and the climate-distance distribution. The directional comparison is preserved: correlation is weaker in introduced comparisons across the fixed specifications, especially CV after count matching; all correlation signs remain nonnegative. CA's remaining .145 difference is modest.

## Interpretation and stopping limits

The broad whole-range pattern (large annual climate displacement despite high overlap in measured floral phenotype distributions) remains the primary robust descriptive finding. Distinguish degree of climate–phenotype distance correspondence from magnitude/direction of phenotype displacement. Results do not establish a biological change in ITV coupling or a causal effect of introduction. Matched scalar distances need not represent similar actual climates, source lineages or locations; native leave-region-out vs introduced/all-native reference definitions differ, and reference records are reused. No independent introduction replicates or sampling intervals; correlation differences are not formal tests. Earlier source-region eligibility remains inherited, not truly observer-free (one additional CV region not available). No new caliper search, external trait work, manuscript or main changes.
