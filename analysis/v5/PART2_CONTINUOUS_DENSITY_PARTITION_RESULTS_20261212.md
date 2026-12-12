# Part II — continuous shared hypervolume density partition: verified empirical results (2026-12-12)

## Completion and audit
Run 48954275928 SUCCESS; actual artifact 16608633098 reopened, SHA256 188e08651387e8663204a36f62a7d503acf1e3373c874fb509a843bec372ed82, all five ZIP members CRC pass. Original 161089 observations. 2013/2013 unconditioned, 899/1040 joint-trait and 778/832 climate comparisons supported. Original geometry replay maximum 2.901e-15. Independent local audit joined original PR218 A and PR285 archives on all exact comparison keys, checked four-region masses, gain/loss, overlap, all geometry fields and additive TV identities; actual shared-TV within previous LP bounds in all 2912 comparisons. Source-free 451 direct integration and 1000 additional four-region probability-vector synthetic tests pass. No independent raw refit.

## Whole range (unconditioned)
Fixed original 95% HDR, Gaussian h=.5, step=.25, record weighting.

| Species | Space | Total TV | Shared TV / total | Balanced shared TV / total | Four-region net mass TV / total |
|---|---|---:|---:|---:|---:|
| CA | annual3 | .751983 | .487781 | .358454 | .608763 |
| CA | flowering3 | .495733 | .787334 | .699320 | .265672 |
| CA | trait3 | .045228 | .838127 | .719059 | .238136 |
| CV | annual3 | .619532 | .507821 | .438642 | .529146 |
| CV | flowering3 | .503684 | .773496 | .661578 | .309127 |
| CV | trait3 | .062393 | .891628 | .871009 | .053262 |

Whole trait shared fractions observer CA/CV .834245/.884206, depth16 .520069/.567290. Balanced shared fractions at depth16 .490621/.455911. For each region, balanced TV = min(gain_mass, loss_mass); sum across four regions + coarse4 TV = total TV. This is a descriptive algebraic decomposition, not actual movement or fitness. Depth16 ratios use averaged additive masses, not mean draw ratios.

## Hard climate exterior versus native
83 matched joint trait/annual3 comparisons (CA21, CV62). Shared TV fraction median CA trait .742777 vs climate .069259; CV .775925 vs .032468. Trait ranges CA .650510–.823496, CV .716901–.834841; all 83 above half. Balanced shared fractions median .674272/.684006 for trait vs .007663/.001021 for climate. Balanced shared > half CA18/21 and CV62/62. Coarse4 fractions median trait .243639/.200968 vs climate .955937/.958599. All 83 trait shared-TV fractions below pooled probability mass in shared HDR (median ratio .808329/.835246): dominance in absolute integrated difference does not demonstrate disproportionate concentration per unit probability mass. Conditioning on climate exterior selects climatic dissimilarity; unconditioned comparisons essential.

## Regional calibration
201 common TDWG3 units (124 introduced, 77 native leave-region-out), all three weights, all three spaces. In all 124 introduced units and all 77 native controls for each weight, trait balanced-shared fraction and trait within4 fraction exceed annual3 counterparts. Shared TV fraction alone trait > annual3 in 124/124 for record and observer, 122/124 for depth16. Native calibration shows this is not invasion-specific. Depth16 trait within4 median introduced CA .5697/CV .5202, native CA .5637/CV .5312. Absolute regional trait TV and fractions are depth-sensitive; no independent replication, causal or statistical-equivalence claim.

## Adoption
Retain continuous R3 geometry (climate displacement and species-specific volume expansion versus shared floral space) and R4 density partition. Distinguish total redistribution mass from relative concentration, and no new categorical or model sweep. Photo measurement, ancestry, phenology and fitness remain unresolved. Main, Part I and manuscript unchanged. Companion local verified ZIP SHA256 fa03e5087192cd26a82da4733cd7126613a0cb60e131fe9cd61be91d614ccb7c, contains source archives, executed summarize.py/check_bounds.py, all output tables and Japanese report. Original 3D model parameters unchanged. No additional raw workflow launched.
