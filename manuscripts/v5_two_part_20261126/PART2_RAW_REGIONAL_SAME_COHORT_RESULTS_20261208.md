# Same-record regional geometry: verified results, 2026-12-08

Run [47949389451](https://github.com/zuizui0223/azami/actions/runs/47949389451) success, source d9ef9dccd6472dd8e92d99b042b7392e35abaa6c. Artifact 16119290273, 114135 bytes, downloaded SHA256 c7bdd044a884a1a77efefea7b05bad1f8ab675b23d25ed48aed4710480a14f64 matches GitHub, CRC passed. Local aggregate checks: geometry identities, fixed native density cutoff within species/space/weight, contrast arithmetic, all three eligible paired bootstrap scopes and all 199 synchronized draws per scope, membership ratios checked. 594 geometry rows, 198 contrast rows, 1791 space-specific bootstrap rows, 4 interval rows, 39 calibration rows, 8 equal-n rows. All estimated volume ESS >=146.29; largest importance mass discrepancy across all regional/weight estimates 0.07716, so some point estimates require numerical caution. No record-level export; not independent ecological replication.

Novel core95 groups: same exact 10182 CA / 13536 CV original observation records used in all three spaces, native 45875/30560. PCA3 retains 89.8354/90.2979% of variance of native standardized 5 climate variables. Full-record Gaussian KDE h=.5 and 95% density content; different common stratified proposal from prior run, fixed native reference across groups. Sharing is intersection / comparison HDR volume.

| Species/scope | Records | Blocks | 5D climate share | 3D climate share | 3D trait share | Trait minus 3D climate | Conditional 97.5% interval of difference |
|---|---:|---:|---:|---:|---:|---:|---|
| CA all novel | 10182 | 11 | .076651 | .176832 | 1 | .823168 | [.446295,.954064] |
| CA south novel | 339 | 2 | .138951 | .255876 | .958097 | .702220 | insufficient blocks |
| CV all novel | 13536 | 28 | .068943 | .190634 | .983515 | .792881 | [.552777,.927494] |
| CV south novel | 2399 | 12 | .031614 | .075017 | .990349 | .915332 | [.740232,.988040] |

Within CV: Australia 196 records/4 blocks, 3D climate .110163/trait .913691; South America 1173/2 blocks, .066274/.973738 (spatially sparse); southern Africa 1025/3, .079932/.985078; NZ 3 records, no estimate. CA Australia 88/1 and NZ 251/1, descriptive only. No direct test of region or hemisphere differences. The new same-group design reduces dimensionality/cohort mismatch but does not remove selection on climate novelty by definition; a difference between the two geometric measures is not a test against independent or randomly reassigned trait data. No causal decoupling, no inference of invasion ancestry or genetic adaptation.

Pooled novelty comparison under observer weights: CA 3D climate .182814/trait .998369; CV .183622/.992398. Inverse 50km observation density weights: CA .552173/.994690 (gap .442517); CV .373293/.927712 (gap .554419). All positive point gaps, narrower under density correction. Not new significance tests. Four equal-n raw native references (same record count as novel): CA .993929–.998695; CV .980048–.980230. Native geographic holdout: across omissions, novel record membership CA .980161–.982911; CV .980866–.982417. Native heldout membership medians .972879/.982456, ranges .8–1/.969293–1. Holdout counts vary; repeated tests of the same novel records not independent. Size alone does not account for observed high overlap in these sensitivities. Original source sampling and photographic limitations remain.

This stage is complementary to, not the explanation of, the historical cell-versus-record difference. Controlled aggregation stage next; old manuscript/main/poster unchanged.
