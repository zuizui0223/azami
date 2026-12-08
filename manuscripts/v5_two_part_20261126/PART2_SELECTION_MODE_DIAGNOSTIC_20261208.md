# Part II — candidate selection-mode diagnostic and weighted uncertainty

Author asks which selection mode is compatible with the current observation data. This is a post-result exploratory diagnostic, not a new confirmatory natural-selection test. Actual response is relative representation in contemporary novel vs analogous climatic occurrences, not survival, seed production or relative fitness. Do not call coefficients Lande–Arnold selection gradients.

## Verified existing aggregate-derived shape
Re-read primary controlled aggregation artifact 16119334326, SHA256 d42a0c0514801c20abd62a326e221dcc66a0cd60cefb4b56696a6fe6e41b43cd, CRC passed, and full raw sequence artifact 16076654347, SHA256 6d5418c2c3d178f41b018b6251fbe401c8173a7cfb632120ccab35e6f6eb9ba4, CRC passed. Same native standardized axes; local geographic weights: equal shared stratum/class mass, equal occupied-cell mass within class. Log relative representation is b*z+c*z² conditional on other two traits fixed at native median. Actual fitted peaks are not adaptive optima.

| Species / boundary | Chroma b | Chroma c | Concave peak z if c<0 | Lower / middle / upper frequency difference (pp) |
|---|---:|---:|---:|---|
| CA raw | .160348 | -.016056 | 4.9934 (outside native q05–95) | -1.503 / -.493 / +1.995 |
| CA old | .601147 | -.125503 | 2.3949 (outside native q05–95) | -11.740 / +3.299 / +8.441 |
| CA surplus | -.002778 | .003959 | NA | -6.233 / +15.732 / -9.499 |
| CV raw | .092084 | -.196717 | .2341 | -6.839 / +11.871 / -5.032 |
| CV old | -.024735 | -.059572 | -.2076 | -3.486 / +3.806 / -.320 |
| CV surplus | .040723 | -.116246 | .1752 | -2.388 / +4.209 / -1.822 |

CV chroma native q05–95 z=[-1.3340,1.9321], CA=[-1.0934,1.9488]. CV relative odds at -1/+1 SD vs native median: raw .7492/.9007, old .9658/.9191, surplus .8547/.9273. CA raw and old curve increase across central native range, but density-surplus is approximately flat. In this geographic target CV chroma is most compatible with a central-representation (stabilizing-selection-like) pattern; CA directional candidate is boundary-sensitive. CV angle c=.015636/.079142/.127427 and outline c=.076667/.034422/.045309 positive, but linear tilt and empirical tails vary; previously record-weighted raw angle c was negative, and geographic weighted estimates have not been tested. Convex shapes do not establish disruptive selection. Neither trait interactions nor fitness measured; no correlational selection or temporal maintenance of polymorphism established.

## Fixed uncertainty diagnostic
- Preserve all source records, same joint-QC roster, local support <=100 km within destination, shared strata (destination × 20° block) and native raw scaling. Four fixed climate definitions: raw_core95, old_core95, raw_density_surplus and independently geographically weighted core95 (the last from the bridge specification). Reconstruct old/new D and primary counts exactly. First three boundaries: replay all 18 geographic-weighted trait curves and marginal tail endpoints from pinned previous local.csv to tight numerical tolerance. No switching to cell medians or selecting a favorable boundary.
- Refit the same six-parameter multivariate conditional representation model with equal shared-stratum/class weight and equal observed-cell mass within stratum/class. All three traits retained. Use two-way block/observer sandwich for pointwise coefficient and fixed ±1 SD log-ratio intervals where covariance is positive semidefinite and >=10 blocks and observers; otherwise missing interval. Report local support counts near -1/0/+1 (fixed ±.2 SD) for both classes, and native q05–95 bounds. No new P values, no significance search. Curvature/tilt estimates alone do not prove fitness mode.
- For every fixed definition and species with >=10 spatial blocks, 199 paired whole-block multiplicity bootstrap draws, refit all six coefficients jointly on retained rows, multiply original target weights by block multiplicity (target strata held fixed); no re-matching, climate-boundary or native-scale re-estimation. Bootstrap also low/middle/high frequency differences. Report 97.5% percentile intervals only if >=190 valid draws; descriptive conditional uncertainty, not simultaneous or an independent confirmatory test. Bootstrap addresses block-level dependence, not independent observer resampling; two-way sandwich is separate. No resampling of genetic lineages. No new model family with trait interactions, no selection of signs.
- Only aggregate estimates, counts, curves' anchor ratios and bootstrap draws exported. Prior manuscript/poster/main untouched. Geographically standardized geometry run 47957075048 still in empirical calculation at last check; no new result yet.

## Literature-based interpretation limits
Lande & Arnold (1983), Evolution 37:1210–1226, doi:10.1111/j.1558-5646.1983.tb00236.x, and Stinchcombe et al. (2008), Evolution 62:2435–2440, doi:10.1111/j.1558-5646.2008.00449.x: directional/nonlinear selection is defined from phenotype–relative fitness association; log-density contrast here is not a fitness regression. Curvature cannot be converted into a selection gradient.
Dalrymple et al. (2020), New Phytologist 228:1972–1985, doi:10.1111/nph.16737: large-scale flower colour relates to both biotic and abiotic factors. Sullivan & Koski (2021), Proc R Soc B, doi:10.1098/rspb.2020.2693 (verified PubMed Central metadata): climatic associations of anthocyanin morphs can reflect plastic or adaptive change. Other flower colour mechanisms and costs remain hypotheses; no pigment concentration or fitness measured in these Cirsium photos.
Horizontal orientation rain-protection/pollen-transfer experiments in Abelia (doi:10.1111/plb.13197) and Platycodon (PMID 35289975), and weather-responsive flower movement in Arabidopsis halleri (PMC12049521), show potential tradeoffs and plasticity elsewhere; no transfer of optimum angle to Cirsium or to image-relative angle. Pollination, climatic stress, source composition, founder effects, plasticity and observation bias remain alternative explanations. No demonstrated balancing or frequency-dependent selection; no inference of genetic standing variation from shared phenotypic space.

## Aggregate-only continuation — 2026-12-08

The geographically standardized bridge run 47957075048 completed successfully; see PART2_GEOGRAPHIC_STANDARDIZED_RESULTS_20261208.md. The new weighted-uncertainty script is committed (4f13654a528293498208f5f77c4de7fb2f031b9e), but workflow registration was stopped by a tool safety check in the previous turn; lookup of .github/workflows/v143-part2-selection-mode.yml returned 404 today. No weighted bootstrap results or new raw-record inference exist. Do not circumvent the failed registration or conflate the existing geometry bootstrap with frequency-curve uncertainty.

Executed a separate local aggregate-only analysis on the three existing ZIPs 16119334326, 16122387381, 16076654347. All SHA256 values match their pinned digests (see above and bridge results), CRCs pass. Reproducible audit added at analysis/v5/audit_part2_selection_shapes_aggregate.py (commit 3b91e7b47e1456496f620f5af198de2f64100294). Independently evaluated 72 existing curves (2 species x 4 definitions x 3 traits x 3 weights), 18 shape-count groups, 18 archived record-weighted +/-1 SD pointwise odds intervals reconstructed from 909 archived curve grid points, and 54 supported regional chroma profile rows. No new P values, no fit or bootstrap. Full shape, monotonicity and observed-range vertex diagnostics in audit script. Conditional relative odds = exp(bz+cz²), anchored to one at native median. Both anchors below/above 1 means +/-1 native SD on each side; not a measured fitness curve or a guarantee across the whole phenotype range. Actual frequencies below q20 and above q80 are marginal and need not match the conditional anchors.

### Weight dependence is decisive
Count of four climate definitions with BOTH +/-1 SD conditional odds below 1 (central-representation pattern), /4:

| Species/trait | All observations, equal record weight | Equal shared stratum/class mass + within-stratum records | Equal shared stratum/class mass + within-stratum cells |
|---|---:|---:|---:|
| CA chroma | 0 | 0 | 0 |
| CA angle | 2 | 1 | 2 |
| CA outline | 0 | 0 | 0 |
| CV chroma | 0 | 2 | 4 |
| CV angle | 3 | 0 | 0 |
| CV outline | 0 | 0 | 0 |

CV chroma both marginal tails decrease 2/4, 1/4, 4/4 respectively. Geographic-weighted point results across four definitions: odds(-1,+1) raw .7492/.9007, old .9658/.9191, surplus .8547/.9273, geographic .9809/.9109. The strongest central pattern is specific to the geographic target, not robust across weighting schemes. CA geographic-weighted chroma has positive linear coefficient and monotone increasing central q05–95 curve in three definitions, surplus essentially flat; raw-record primary core95 slope has opposite sign. CV angle has both anchors above 1 only 1/4 geography definitions, CV outline 2/4. Positive curvature alone cannot be classified as disruptive-like; slopes matter and observed central range may not include the minimum. Do not call these balancing selection. No direct between-species difference test.

### Existing uncertainty, not new weighted intervals
Reconstructed original record-weighted conditional +/-1 odds and pointwise 95% intervals using original coefficient SEs, t df, and the archived log-ratio CI width at each of 101 native percentile grid points. For every available species/definition/trait, recovered the covariance term by solving Var(L(z))=z² Var(b)+2z³ Cov(b,c)+z⁴ Var(c), checked PSD and reconstructed every archived variance (909 points). No model refit, no new tests or adjusted inference.

| Species / raw core95 | Trait | Odds(-1) [pointwise 95%] | Odds(+1) [pointwise 95%] |
|---|---|---|---|
| CA | chroma | 1.1751 [1.0253,1.3467] | .8886 [.8213,.9613] |
| CV | chroma | .8271 [.7074,.9670] | 1.0761 [.9755,1.1870] |
| CV | angle | .9418 [.9024,.9830] | .9661 [.9348,.9985] |

The CV raw-core95 record-weighted angle quadratic term was the one previously Holm24-supported coefficient (P=.043674); alternative definition and geographic weighting do not preserve its negative curvature. CV chroma original curvature Holm24=.101828; no prior joint trait-block Holm12 support. All archived record-weighted CV surplus anchor intervals include 1. CA surplus covariance unavailable. The existing pointwise intervals cannot transfer to geographic weights.

### Does CV central representation recur within destinations?
Previously computed raw-core95 local-profile aggregates, not the geographic stratum/cell target. Use same support gate of >=20 analogous and novel records and >=3 distinct spatial blocks per class for descriptive cross-region comparison. Other North America (7278/5069 observations, 9/9 blocks), Australia (455/112, 4/4) and southern Africa (914/595, 3/3) all show positive middle-chroma frequency differences under record/observer/inverse-local-density weights. Differences in pp:
| Destination | Record | Observer | Density |
|---|---:|---:|---:|
| Other North America | +2.960 | +2.772 | +6.342 |
| Australia window | +8.104 | +1.125 | +6.171 |
| Southern Africa | +4.220 | +5.641 | +14.502 |
Only other North America has both marginal tails declining under all three weights. Australia high tail increases under observer/density weights; Africa low tail increases under raw weights. South America has only two spatial blocks per class and 72/928 observations, middle +.814/+3.831/+39.036, sparse and especially density-sensitive. Under alternative density-surplus definition, other North America middle frequency decreases for all three weights (-2.838/-1.643/-2.461 pp). No region-specific p-values, no independent lineage replication; the profile weights are those from the existing full local cohort, not separately geographically standardized within destination.

### Updated biological interpretation
Retain strong shared-phenotype-space result. Most promising candidate for *geographically standardized* phenotype composition is CV chroma central enrichment (consistent with stabilizing-selection-like representation, conditional on chosen geographic target); CA high-chroma shift is a weaker directional candidate. These are cross-sectional distributions, not measured selection, heritable response or an established evolutionary trajectory. Existing record-weighted data emphasize a different conditional shape, and regional results are not uniform across boundaries. No claim of a robust natural selection regime or universal divergent regimes between species. The next required empirical step remains the fixed weighted uncertainty diagnostic, which has not been run. No manuscript/poster/main changes or protected data export.
