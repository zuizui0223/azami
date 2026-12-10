# Part II simple regional TPD atlas — verified whole-head results (2026-12-10 JST)

Run 48447547976 SUCCESS (job 148815059107, source 55805cc6). Downloaded aggregate artifact 16354909785; independently inspected actual mounted ZIP, SHA256 009e226a9260a428c5bc839fcc6faf87b166f65c3c39a2026a277fbbf75fde87 matches API, all 7 member CRCs pass. Receipt COMPLETE. 421 regional summaries, 501 support rows, 28 correlations. TV + overlap identity maximum discrepancy 2.22e-16, TV equals mean of proposal-half TVs to 1.11e-16. Min numerical integration ESS 3195.90/4096, median absolute half TV difference .003744, maximum .027988; these are MC diagnostics only, not sampling intervals. Source cohort 161089 complete observations; all original eligibility, native climate labels and public bee source gates passed. Full original 3 representative photographic traits, h=.5 Gaussian KDEs, common present-day whole-native species reference, equal cell and observer weighting primary, equal record sensitivity. Distinct estimand from historical R3 geometry, core-exterior TPD and R4 local within-introduced comparisons; do not substitute values.

## Whole head-space overlap and variation
| Species/scope | N introduced / blocks | TPD overlap cell-observer | record overlap | trace of introduced trait covariance / native trace cell-observer | record trace ratio |
|---|---:|---:|---:|---:|---:|
| CA all |40577/17|.913161|.955597|.838330|.888907|
| CA north |39617/13|.912076|.955117|.831162|.888929|
| CA south |960/4|.851339|.926696|.925269|.887195|
| CV all |44077/34|.934481|.937188|1.017459|1.014517|
| CV north |36828/21|.917969|.925206|1.040467|1.031137|
| CV south |7249/14|.926881|.946654|.925656|.919495|

Ratios computed directly from existing 3 marginal SDs as sum of squares, native common trait units. These are total regional observed phenotypic covariance traces, NOT local within-cell variance, geometric volume, genetic diversity, or estimates of founder effects. Both weights show lower total variation for CA all and CV south relative to native, CV north slightly above native. CA southern-northern trace difference is not stable across weight definitions. CA south has only four spatial blocks. Hemisphere contrasts descriptive; no direct differences or equivalence tests. Annual W1 north/south CA .752969/1.816944, CV .824642/1.851390; flowering W1 .371731/.528376, .463845/.487496. CV trait overlap remains high despite larger southern annual climate distance; no explanation of this result or inference about convergence.

TDWG1 primary cell-observer overlaps: CA Europe .560548 (22 obs), Australasia .840960 (939), North America .912844 (39595); CV Africa .900075 (2167), temperate Asia .670872 (48), Australasia .905537 (3838), Pacific .745788 (82), North America .914620 (35984), South America .878680 (1958). Small regions clearly vulnerable to finite-sample effects; do not select outliers as biological cases. See full aggregate rows.

## Descriptive regional correspondence and finite-depth caution
All eligible TDWG3 region units, equal region weight. No p values, shared native reference and region dependence.
| metric | CA cell-observer (51 regions) | CV cell-observer (76 regions) | CA record | CV record |
|---|---:|---:|---:|---:|
| annual W1 |+.568326|+.278688|+.261448|+.128859|
| flowering W1 |+.390498|+.325085|+.177647|+.251183|
| nearest observed native km |+.009050|-.193219|-.032760|-.232563|
| biome TV |+.259838|+.039357|+.304382|+.008081|
| bee taxonomic Simpson, mapped-only |+.157839 (50)|-.100703 (73)|not calculated|not calculated|
| bee phylogenetic Simpson, mapped-only |+.234958 (50)|-.097556 (73)|not calculated|not calculated|

CV leave-one-continent ranges retain respective signs for annual (.221053,.336016), flowering (.264771,.450877), geo (-.429825,-.149191) in cell/observer primary. But CA only 3 continents (mapped 2), so omission gate does not permit this diagnostic. These ranges do not address sampling bias. Bee coefficients use distinct same-grid-supported reference/recipient cohorts. No ranking of causal contributions.

Important additional aggregate-only audit using existing split-observer crossproduct (not a new fit, not same metric/scale as TV). TDWG3 TV is strongly negatively correlated with regional record and observer counts: CA primary rho=-.8843/- .8961, CV -.7563/-.7438. Finite-sample density differences and actual geographic coverage can be mixed. Do not treat raw TV correlations as biological explanation. On the same regions with both observer halves supported, compare TV vs signed crossfold inner product of embedding differences. CA 50/51, CV 74/76 eligible, 35/50 and 56/74 positive Q; Q may be negative, not a significance test. 
| metric | CA TV, Q same support | CV TV, Q same support |
|---|---:|---:|
| records |-.8773,-.1677|-.7392,+.1002|
| annual W1 |+.5450,+.1924|+.2984,-.2363|
| flowering W1 |+.3532,+.0650|+.3595,+.0961|
| native km |+.0708,+.1252|-.1355,-.2891|
| biome TV |+.2272,+.0181|+.0319,-.3059|

Record-weight Q annual CA -.0053, CV -.2175; flowering -.1112,+.0659. Q correlations are a descriptive robustness check with another distribution metric and different per-fold weights, not exact bias correction of TV or causal validation. Shared populations and sampling patterns still possible. No strong general environmental association established. The existing independent-observer diagnostic is sufficient to warn against overinterpreting the large TV-depth association; no additional fitted models, new thresholds or significance searches. Distinguish actual variation from estimation and sampling depth. 

## Current main line
Run 48449297978 passed synthetic projected-density/variance/observer and public-source checks, restored protected data; six projected modules and same-range isolation calculations in progress; no module artifact at this check. When complete verify the exact same support and integrate the seven subsets using join_regional_modules_isolation.py, and report local variation vs within-range isolation. No new workflow while existing companion is running. Retain all prior nulls, no main/manuscript changes. Founder interpretation needs actual source/history/genetics; these observed patterns alone neither demonstrate nor exclude founders.
