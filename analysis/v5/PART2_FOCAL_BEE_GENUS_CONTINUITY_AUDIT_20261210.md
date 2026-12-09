# Focal bee taxonomic continuity beyond Apis and Bombus — 2026-12-10 JST
Author's biogeographical-discontinuity question. Supplemental descriptive audit of the already verified GloBI inventory, not a new ecological model or claim of functional replacement. Reopened exact public aggregate 16302777674, SHA256 989e15bd3286a4ae45975780e7f1a0f99dd65ebcce7f277709097d11fbb6acbe, all nine ZIP CRCs pass. Reopened the original bee source inventory 16298216512, hash f5a6eba87b6b8955cb286ea5b61a4d3f760c928c95a1a468c9a53edb11d8f1db and all five ZIP CRCs pass; original author R code confirms first two underscore-delimited consensus tree tip tokens and final >5 species grid filter. Run 48341343640 source restoration and synthetic tests complete; empirical analysis in progress at this check. Do not rerun before checking its actual outcome.

## Recorded-list sensitivity
Use focal_taxon_context_inventory.csv, exact scope flower_visit_or_pollinates, observed_native/observed_introduced. Genus is first token of recorded bee_name. Sum record counts within each taxonomic label, deduplicate lists. No other interaction types, no assignment of unrepresented ecoregions. Remove all Apis and Bombus names as a descriptive sensitivity, not a claim all members are introduced or functionally identical. Compare whole native/introduction rosters and a fixed Palearctic-to-Nearctic-only contrast. 
| Species | comparison | native/introduced records | native/introduced/shared species names | name Sørensen overlap | native/introduced/shared genera | genus Sørensen overlap |
|---|---|---|---|---|---|---|
| CA | all |693/432|38/54/4|.086957|11/16/7|.518519|
| CA | excluding Apis/Bombus |35/83|21/26/1|.042553|9/14/5|.434783|
| CA | PA–NA all |693/428|38/53/3|.065934|11/16/7|.518519|
| CA | PA–NA excluding |35/83|21/26/1|.042553|9/14/5|.434783|
| CV | all |379/535|32/63/4|.084211|10/20/8|.533333|
| CV | excluding Apis/Bombus |25/164|15/33/1|.041667|8/18/6|.461538|
| CV | PA–NA all |379/517|32/58/2|.044444|10/20/8|.533333|
| CV | PA–NA excluding |25/162|15/31/1|.043478|8/18/6|.461538|

Apis/Bombus fractions of records native/introduced CA .949495/.807870; CV .934037/.693458. Shared non-Apis/Bombus genus names CA Andrena, Halictus, Hylaeus, Lasioglossum, Megachile; CV Andrena, Anthidium, Halictus, Lasioglossum, Megachile, Pseudoanthidium. Name identities are as reported, not taxonomic validation or evidence of effective pollination. Comparisons dominated by two or three source-citation strings per range; native/introduced different study and sampling effort. Non-Nearctic introduced records CA4 (all Apis/Bombus), CV18 (16 Apis/Bombus). Realm is not hemisphere.

## Equal-record-depth diagnostic
Fixed 2000 multivariate hypergeometric draws without replacement per range, match smaller observed total record count, seed 20261210; species alphabetical, scopes all then excluding, species-name then genus. Each draw computes incidence Sørensen overlap. Quantiles describe rarefaction of this specific archived record list, NOT a population confidence interval; no adjustment for study, geography, detectability, source dependence or observational effort.
| Species | scope | records/range | rarefied species-name overlap mean [2.5%,97.5%] | rarefied genus overlap mean [2.5%,97.5%] |
|---|---|---:|---|---|
| CA | all |432|.076036 [.046512,.096386]|.525988 [.461538,.583333]|
| CA | excluding |35|.051941 [0,.058824]|.421732 [.315395,.555556]|
| CV | all |379|.088564 [.067416,.097561]|.553157 [.461538,.640000]|
| CV | excluding |25|.023518 [0,.086957]|.396906 [.235294,.615625]|

Record-mass overlap (sum min of two normalized recorded frequencies) for names/genera: CA .125842/.771044 and excluding .028571/.263339; CV .064755/.708401 and excluding .012195/.250000. Thus the high genus-level record-mass overlap depends substantially on Apis/Bombus dominance; incidence overlap remains higher than names after removal. Do not confuse presence-list richness and observed record mass, neither estimates true visitation probability. Small remaining native record depth is explicit. Descriptive secondary audit, no p-values or causal inference. No further GloBI fitting given geographic coverage limitations.

Reproducible computation: for each species and scope as above, pivot_table(index=taxonomic_name,columns=context,values=records,aggfunc=sum,fill_value=0), order columns observed_native/observed_introduced, transpose to two arrays; n=min(row sums); numpy.default_rng(20261210).multivariate_hypergeometric(counts,n,size=2000)>0 separately per range; overlap=2*row_sum(A&B)/(row_sum(A)+row_sum(B)); same RNG reused in ordered loop. Exact lists use sets; record mass uses normalized counts. All source rows are aggregate.

## Interpretation of active potential-fauna analysis
The independent published modeled bee distributions are biologically richer than RESOLVE labels, but the published range models themselves use environmental variables. Their composition is not a climate-independent covariate by construction. Incremental predictive improvement over climate/geography, if present, is not evidence identifying a causal biotic effect. Same fixed donor/target support and score rules remain, no new regressions, no outcome-based choice of taxonomic levels. No private source export, no main/manuscript changes.
