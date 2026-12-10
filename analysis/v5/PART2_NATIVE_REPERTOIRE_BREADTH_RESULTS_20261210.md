# Native geographic repertoire breadth — verified empirical result (2026-12-10 JST)

## Provenance
Fixed design: PART2_NATIVE_REPERTOIRE_BREADTH_DESIGN_20261210.md.
Run 48447317336, analysis head cedc7171c0fb7e918f836f5a96a52057a11d1847. Both jobs succeeded (CA 148814273101, CV 148814272717).
Downloaded actual aggregate ZIPs; SHA256 matches Actions metadata, all six members pass CRC, expected keys and sample budgets checked; 104 score rows + 4 support rows per species, paired identities max absolute errors CA 2.10e-15, CV 2.11e-15. No private records or coordinates in aggregates.
- CA artifact 16355133838, e1b15645de63763a0a988ec62cf77938ba520b9bb4a5464ba2ae451b89f6dbaf
- CV artifact 16355560793, 45176c5d015bc30f56520b25652fa6a2751bc0bdf31aa1587e70e350689576f8

## Primary results
Four versus one native geographic block, 32 unique observers and 32 records per library, 16 paired draws, fixed h=.5, native-training-only scales, disjoint observer folds and target block exclusion. Positive gains favor four blocks. Conditional pointwise 95% block-bootstrap intervals, not familywise or source-library-unconditional inference.

| Target | Species | Blocks | Eligible records | Log-density gain | Energy-score gain |
|---|---|---:|---:|---|---|
| Introduced all, uniform anchor | CA | 11 | 40520 | .021246 [.005294,.039346] | .001596 [-.002320,.006709] |
| Introduced all, uniform anchor | CV | 22 | 43992 | .015228 [.002472,.028642] | .001732 [.000118,.003989] |
| Introduced all, nearest climate anchor | CA | 11 | 40520 | .003184 [-.025279,.036889] | -.002219 [-.005609,.000744] |
| Introduced all, nearest climate anchor | CV | 22 | 43992 | -.017779 [-.046234,.009768] | -.003716 [-.008392,.001097] |
| Introduced core95 exterior, uniform | CA | 8 | 10173 | .022360 [-.011803,.071817] | .000824 [-.003325,.006087] |
| Introduced core95 exterior, uniform | CV | 16 | 13442 | .013314 [-.001470,.029063] | .002824 [.000236,.005326] |
| Native pseudo, uniform | CA | 17 | 45822 | -.003834 [-.025855,.022868] | .003418 [.000596,.006433] |
| Native pseudo, uniform | CV | 11 | 30548 | .007122 [-.020287,.028714] | .003110 [.001270,.004882] |

Uniform-anchor all-introduced mean source pairwise span CA 538.1 to 2448.8 km; CV 505.5 to 2302.7 km. Coverage CA .908629 to .914626, gain .005997 [.002322,.009727]; CV .895458 to .895977, gain .000519 [-.003080,.003942]. Effective evaluation support differs among classes; no direct contrast of exterior vs interior, native vs introduced, anchor policies or species. The core95 exterior is peripheral/underrepresented climate, not necessarily globally unprecedented climate.

## Parametric comparison (fixed M0)
All-introduced uniform-anchor mean log scores:
- CA single KDE -4.280224, multi KDE -4.258979, moment-matched Gaussian -4.172056. Multi minus Gaussian -.086923 [-.153471,-.013182].
- CV single KDE -4.453243, multi KDE -4.438015, moment-matched Gaussian -4.276934. Multi minus Gaussian -.161082 [-.223337,-.110087].
The Gaussian outperforms multi KDE in all 16 prespecified species/domain/scope/anchor combinations by conditional pointwise intervals. It is fitted to M2's geographically dispersed library, including kernel variance, not a point/mean-only predictor. This is evidence against necessity of a nonparametric mixture at this sample budget, not against geographic breadth. There is no single-block Gaussian versus multi-block Gaussian comparison. Do not infer absence of multimodality, or any causal adaptation/fitness result.

## Decision
Small positive logscore gain for both species under random anchors; CV additionally positive energy gain. Under nearest-climate anchors, neither species has clear positive all-introduced gain. Exterior log gains and native pseudo log gains are uncertain. Predictive value of distributed contemporary variation is partial and benchmark-dependent, not robust evidence of a special invasion advantage, climatic novelty effect, or evolutionary process. Differences among anchor/class/species effects were not directly tested. Geometric average density ratio exp(gain) approximately 1.0215 CA and 1.0153 CV (not percent accuracy).
Retain as a fixed predictive extension, not a replacement of R3/R4. No outcome-driven tuning, rerun or new claims. R3 observed space sharing remains the stronger evidence; R4 and prior adverse transfer results remain unchanged. No manuscript/main edits or restricted source export. Independent measurement validation, actual flowering stage, historical sources, and correlated observers/block dependence remain limitations.
