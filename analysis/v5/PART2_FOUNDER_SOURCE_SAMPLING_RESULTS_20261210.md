# Founder/source-sampling compatibility — completed aggregate reference (2026-12-10)
Design frozen b67412c556a6b6681139514e86e093ca5024e41c. Actual PR234 ZIP16377071557 downloaded locally; SHA256 02615e39ee78e2e775d924c4cf0e9a2370cae81139a21614944c73bd2bb866a2 and all six CRCs verified. Replayed 7839 regional endpoints, all 10452 depth draws, target-minus-reference and covariance trace identities; 201 region/range groups, 40/50 CA and 37/74 CV. Script 215c42833a1912d51256df441061666ede957609, exact Git blob e6d448ac46d506a736a82d4c0ba3de469b9e0a02 matches locally executed file (SHA256 cdcf575302613d57da1a0a2d6121f7ad440bf20849c6cb3fee025bf33c0f7b60). Local self-tests and all 20,000 replicates per condition completed; 90 observed,192 frequency,780 moment,48 joint-lower,195 native-category rows; unique keys, interval ordering and arithmetic independently checked. Full CSVs, receipt and exact code exported separately as ZIP, no raw records or source keys. Run: python analysis/v5/part2_founder_source_sampling.py <original_aggregate.zip> --out <output_dir>. No remote workflow run in this extension.

## Direct region-equal observed values (observer weights within regions)
|Species|Low chroma native / introduced|Within-region trace native / introduced|Between-region centroid trace native / introduced|Total trace native / introduced|
|---|---|---|---|---|
|CA|.1972/.170281|2.730650/2.414757|.038376/.024500|2.769025/2.439257|
|CV|.1723/.148420|2.864350/2.965762|.042682/.052633|2.907032/3.018396|
Within/between ratios CA .884316/.638430, CV1.035405/1.233160. These are TDWG3 target moment summaries, not PR218 1-degree or PR234 native-calibrated excess. Depth16 direct differences −.0414/−.0329 low-chroma (not original excess), trace −.1581/+.0120; moment depth16 only descriptive because finite draws average variance. All native region sources selected uniformly independent of target traits.

## Primary finite-founder frequency reference
Fraction of replicates at or below observed regional mean low-chroma frequency, percent; K=1 source region, observer primary. F=infinite uses source mixture frequency without founder draw; F finite uses a binomial equal-contribution sample independently per source group. These are conditional Monte Carlo reference fractions, NOT p-values for a biological founder hypothesis or probabilities of actual mechanisms.

| Source sharing | F | CA | CV |
|---|---:|---:|---:|
|Independent recipient TDWG3|infinite|.020|0/20000|
|Independent recipient TDWG3|10|8.485|5.420|
|Independent recipient TDWG3|50|.565|.275|
|Independent recipient TDWG3|200|.085|.015|
|Shared within recipient TDWG1|infinite|22.920|32.180|
|Shared within recipient TDWG1|10|40.570|47.155|
|Shared within recipient TDWG1|50|37.265|38.015|
|Shared within recipient TDWG1|200|30.510|33.915|
|One shared source globally|infinite|22.535|35.300|
|One shared source globally|10|39.785|48.640|
|One shared source globally|50|38.670|42.465|
|One shared source globally|200|33.300|38.635|

Independent K=2,4,8 with F=infinite: zero among 20,000 in both species/weights. Under record weights independent K1 F10 fraction CA9.615%, CV1.010%; F50 CA.895%, CV.010%; F200 CA.050%, CV0/20000. Hence do not claim independent small bottlenecks always adequate. Shared TDWG1 K1 F=infinite record CA27.100%, CV27.615%; K8 observer CA3.900%, CV3.665%, record CA3.280%, CV.605%. Mixing additional unbiased independent source regions narrows the reference spread; shared origins increase correlated regional departures. F and K arbitrary illustrative, not estimated; source group size is not census number of introductions.

## Continuous moments: joint limitations
Source-mixture only (no finite-founder multivariate draws). Independent K1 observer within trace reference CA [2.6042,2.8578], CV [2.7790,2.9498], both observed outside (lower CA, higher CV); CA between trace [.02273,.05699], CV [.03099,.05420] includes observed. Shared within TDWG1 K1:
|Species|Low chroma central95|Within trace central95|Between trace central95|Observed all within separate ranges?|
|---|---|---|---|---|
|CA|[.11531,.33162]|[1.99620,3.54225]|[.000054,.029692]|yes|
|CV|[.09786,.28186]|[2.28615,3.44373]|[.002538,.050129]|no (between observed .052633)|
CA all three observed in separate reference ranges under both record and observer weights; CV record does lie in all three marginal ranges, observer does not. This is not a joint likelihood or mechanism fit; all-three-lower statistic is directional and cannot test simultaneous magnitude agreement. Global shared source always produces zero between-region centroid variation by construction, inconsistent with nonzero observed values. K>1 in shared models further reduces between trace. Geographic group sizes highly imbalanced (CA 46/50 North America, CV57/74); shared-source simulations therefore explore dependency extremes, not independent continental evidence. No need to tune an intermediate correlation to match outcomes.

## Interpretation and next gate
Low-chroma depletion is compatible with source-composition bias and correlated founding histories without assuming selection; independent equal-probability regional source sampling alone rarely generates the observed mean. CA variance pattern more consistent with constrained geographic source mixtures than CV, but neither proves genetic bottleneck, distinct species mechanisms or temporal change. Present source populations not ancestral; an observed floral mark is not a heritable genotype, and measurement, sex, flowering stage, drift after introduction, differential reproduction, propagule pressure and repeated introductions unresolved. No source identity inferred, source trait weights fitted, genetic founder size estimated, or causal comparison of selection versus drift. Next meaningful distinct evidence is population-genetic or archival source assignments independent of trait results; only then condition source probabilities and test recipient frequencies/continuous distribution on held-out groups. Full raw joint founder-vector simulation would need authenticated record-level source and founder/descendant assumptions; this aggregate run deliberately avoids pretending to have those. Prior R1–R4, main, and manuscripts unchanged.
