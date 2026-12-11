# Part II 全PR監査 — 2026-12-11
## 確認範囲
GitHub connected owner PR listing, state=all, limit=400: 266 unique PRs #1–269; 265 nonempty descriptions. Numbers #85/#88/#98 verified as issues by direct fetch, not missing PRs. All titles/descriptions retrieved and screened for current and historical Part II context. This is a metadata screening plus selected primary-result-report audit, NOT a claim that every diff, CSV, artifact or original fit was independently reread/recomputed. Exact selected older reports reopened this turn as listed below. Previously verified empirical evidence remains in PR246 and original result ledgers. No original protected-source restore, permission modification, new model fit, manuscript or main edits. Search endpoint initially returned only the three issues; full owner PR listing used instead and numeric gaps independently checked. No claim about future PRs.
Scope classification is a working metadata-based triage, including shared provenance and manuscript dependencies in "関連候補", not a definitive audit of all file contents. Part I-only and historical Chapter 1 implementation remain in inventory.
## Additional findings / corrections
- #146/#152/#170 (old V4, distinct cohorts/scale): original CV RSDS–chroma positive in both arms (native +.136883, introduced +.134504; Holm .102398/.014568). Different significance does not imply different slopes. #164 climate-only revised model did not preserve the chroma Holm result. #170 X-only direct range-by-climate family 0/80 Holm, not the same covariates as V4; separate variable subset selection improves only1/8 out-of-sample targets. Retain historical findings and adverse results, not a unified fitted model.
- #166 original verified report reopened at f28b0727: CV introduced BIO05×RSDS chroma -.088454, pointwise interval [-.137027,-.039881], Holm32=.01146 (n27200). No-elevation sensitivity -.085138, Holm32=.02409. Conditional RSDS slopes at BIO05 z=-1/+1 are +.16661/+.06160. Native interaction -.011875 (raw P=.843); no direct three-way range contrast. Important exploratory context-dependent climate association, not demonstrated invasion-induced change or heat/pigment mechanism. BIO05 warmest-month Tmax differs from current annual mean and seasonal-deviation Tmax.
- #179 native-periphery report at 519a1f86: CV native climate heldout low5 quadratic chroma -.204902, Holm24=.046875; trait-block Holm12=.257812; native PCA-core95 primary unsupported. Central 80% width39.094→32.548 C*, both tails decline. Native peripheral concentration means introduced local central concentration is not necessarily unique to invasion. Historical CV introduced core95 curve concavity, no overall omnibus gate, distinct definitions, no direct slope/optimum comparison. #213/214 introduced local CV middle frequency +.145508 and variance -.329647, conditional intervals exclude zero; not general higher chroma, strict Stability PR198 both two-way intervals cross zero. #215 chroma-only eligibility retains local direction but arbitrary missingness bounds include zero.
- #198 raw stock R hypervolume and observation-level reports reopened at d0068448: trait HDR sharing CA .978014/CV .973947 (native vs core95 exterior), actual exterior records in native trait boundary .978393/.979610. This is distinct MC method, not independent biology or sampling CI. Most old exterior records classified Stability on availability-adjusted definitions; not necessarily unprecedented climates. Broad CV annual-distance low-chroma slope +.015856 [.000188,.031523] and photographed-month-distance -.025749 [-.038229,-.013268], mean-chroma opposite direction -.074375/+ .064929, conditional pointwise, 1632 exploratory effects, not familywise finding. Local low-tail effect cannot be reduced to sampled-geographic distance under fitted adjustment, not a causal climate test. Final strict Stability two-way inference unresolved.
- #219 exact report reopened aa4972cb: equal 32-observer libraries with four vs one native geographic block give small positive all-introduced logscore gains CA+.021246/CV+.015228 (uniform anchor); nearest-climate gains unresolved; exterior logscore uncertain and Gaussian beats multi-block KDE. Geographical breadth information partially helpful, not special invasion advantage.
- #220 c29b5bc8: no robust introduced destination climate-distance/trait-distance association; CA support inadequate, CV intervals zero-crossing. #221 aea45029: all six multi-block destination profiles show low chroma AND high projected-outline decreases in both disjoint observer halves; CV one-block Pacific exception for low chroma. Whole joint signed profile transfer worse than zero-change, local shift transfer worse generally and only two destinations supported. Distinguish shared directional endpoints from transferable whole distribution and actual historical convergence.
- #222 95bef5ee: climate-blind 900km atlas low-chroma CA .193486→.172372/CV .182262→.150195; CA local trace ratio .873594/CV .992878. All 24 field validation gains negative. #223 a20ed7b8: CV monthly climate joint heldout log-loss gain above region +.020205 [.006641,.033031], region+space +.016965 [.000741,.031415]; low-tail Brier gains positive; CA adverse. Joint aggregate frequency difference reconstruction not improved in CV. Distinct predictors/time scales, not controlled temporal effect. #224 design only at retrieved head; no result report or push runs returned at exact head. Existing strict support failure evidence in #227 and PR259 report; do not label #224 itself independently completed without verifying its run.
- #183/184/178/179 older H3/H4 analyses preserve failed omnibus, class-frequency versus mean differences, and primary/sensitivity gates. #230 and #229 historical comparisons supplementary, no dated floral phenotype trajectories.
## Consequence for current synthesis
The strongest central claim remains extensive shared measured floral repertoire amid geographically organized climatic redistribution, especially BIO15 occupation in both directions. However, refine the third result: distinguish global CV chroma mean elevation from local climate-periphery middle enrichment (also possible in native samples), and destination-level recurring low-chroma/high-outline depletion from failed whole-profile transfer. Add old temperature×radiation evidence as secondary historical result, and keep direct range-interaction uncertainty explicit. No pooled significance claims across historical/current analyses, no causal/ancestral/fitness claim, no universal convergence or identified dry-season mechanism. Current S2 continuous BIO12×BIO15 model still unestimated due to documented source-access dependency.
## PR inventory
| PR | state | preliminary scope | title |
|---:|---|---|---|
| [#1](https://github.com/zuizui0223/azami/pull/1) | closed | 旧基盤・Chapter 1（一覧スクリーニング） | [codex] Add Cirsium floral trait architecture scaffold |
| [#2](https://github.com/zuizui0223/azami/pull/2) | closed | 旧基盤・Chapter 1（一覧スクリーニング） | Redesign Chapter 1 as global multi-trait image-derived macroecology |
| [#3](https://github.com/zuizui0223/azami/pull/3) | closed | 旧基盤・Chapter 1（一覧スクリーニング） | Ch.1: establish image-level annotation foundation |
| [#4](https://github.com/zuizui0223/azami/pull/4) | closed | 旧基盤・Chapter 1（一覧スクリーニング） | Ch.1: add annotation-manifest CI and smoke test |
| [#5](https://github.com/zuizui0223/azami/pull/5) | closed | 旧基盤・Chapter 1（一覧スクリーニング） | Ch.1: add local blinded trait-annotation app |
| [#6](https://github.com/zuizui0223/azami/pull/6) | closed | 旧基盤・Chapter 1（一覧スクリーニング） | Ch.1: implement reproducible global iNaturalist collection pipeline |
| [#7](https://github.com/zuizui0223/azami/pull/7) | closed | 旧基盤・Chapter 1（一覧スクリーニング） | Fix TypeError when writing bool values into StringDtype DataFrame columns in trait ontology validation |
| [#8](https://github.com/zuizui0223/azami/pull/8) | closed | 旧基盤・Chapter 1（一覧スクリーニング） | Ch.1 submission-readiness review + representative trait-measurement certification (priority 1) |
| [#9](https://github.com/zuizui0223/azami/pull/9) | closed | 旧基盤・Chapter 1（一覧スクリーニング） | Fix trait audit app startup on Streamlit Cloud |
| [#10](https://github.com/zuizui0223/azami/pull/10) | closed | 旧基盤・Chapter 1（一覧スクリーニング） | Build representative human holdout for Chapter 1 primary traits |
| [#11](https://github.com/zuizui0223/azami/pull/11) | closed | 旧基盤・Chapter 1（一覧スクリーニング） | Simplify Chapter 1 human holdout to 360 + 90 tasks |
| [#12](https://github.com/zuizui0223/azami/pull/12) | closed | 旧基盤・Chapter 1（一覧スクリーニング） | Replace primary trait categories with continuous automated measurements |
| [#13](https://github.com/zuizui0223/azami/pull/13) | closed | 旧基盤・Chapter 1（一覧スクリーニング） | Correct continuous colour masks and signed head orientation |
| [#14](https://github.com/zuizui0223/azami/pull/14) | closed | 旧基盤・Chapter 1（一覧スクリーニング） | Audit continuous-trait QC and integrate involucre supplements |
| [#15](https://github.com/zuizui0223/azami/pull/15) | closed | 旧基盤・Chapter 1（一覧スクリーニング） | Add audited historical constraints and PGLS sensitivity |
| [#16](https://github.com/zuizui0223/azami/pull/16) | closed | 旧基盤・Chapter 1（一覧スクリーニング） | Clean and harden Chapter 1 for manuscript submission |
| [#17](https://github.com/zuizui0223/azami/pull/17) | closed | 旧基盤・Chapter 1（一覧スクリーニング） | Freeze Chapter 1 manuscript scope and novelty position |
| [#18](https://github.com/zuizui0223/azami/pull/18) | closed | 旧基盤・Chapter 1（一覧スクリーニング） | Run exhaustive all-photo continuous inference before thinning |
| [#19](https://github.com/zuizui0223/azami/pull/19) | closed | 旧基盤・Chapter 1（一覧スクリーニング） | Run one-off exhaustive queue build |
| [#20](https://github.com/zuizui0223/azami/pull/20) | closed | 旧基盤・Chapter 1（一覧スクリーニング） | Execute exhaustive all-photo queue build |
| [#21](https://github.com/zuizui0223/azami/pull/21) | closed | 旧基盤・Chapter 1（一覧スクリーニング） | Execute exhaustive inference pilot on shard 1 |
| [#22](https://github.com/zuizui0223/azami/pull/22) | closed | 旧基盤・Chapter 1（一覧スクリーニング） | Fix nested artifact path resolution for exhaustive shard inference |
| [#23](https://github.com/zuizui0223/azami/pull/23) | closed | 旧基盤・Chapter 1（一覧スクリーニング） | Keep failed exhaustive image downloads in the audit instead of aborting shards |
| [#24](https://github.com/zuizui0223/azami/pull/24) | closed | 旧基盤・Chapter 1（一覧スクリーニング） | Execute robust exhaustive inference pilot on shard 1 |
| [#25](https://github.com/zuizui0223/azami/pull/25) | closed | 旧基盤・Chapter 1（一覧スクリーニング） | Execute full exhaustive all-photo continuous trait inference |
| [#26](https://github.com/zuizui0223/azami/pull/26) | closed | 旧基盤・Chapter 1（一覧スクリーニング） | Recover exhaustive merge from completed shard artifacts |
| [#27](https://github.com/zuizui0223/azami/pull/27) | closed | 旧基盤・Chapter 1（一覧スクリーニング） | Extract compact summary from final exhaustive artifact |
| [#28](https://github.com/zuizui0223/azami/pull/28) | closed | 旧基盤・Chapter 1（一覧スクリーニング） | Run exhaustive within-species climate analysis |
| [#29](https://github.com/zuizui0223/azami/pull/29) | closed | 旧基盤・Chapter 1（一覧スクリーニング） | Run hierarchical SPDE-INLA environment analysis with XGBoost benchmark |
| [#30](https://github.com/zuizui0223/azami/pull/30) | closed | 旧基盤・Chapter 1（一覧スクリーニング） | Add joint multivariate hierarchical TMB spatial model |
| [#31](https://github.com/zuizui0223/azami/pull/31) | closed | 旧基盤・Chapter 1（一覧スクリーニング） | Add lightweight grouped SPDE-INLA environment analysis |
| [#32](https://github.com/zuizui0223/azami/pull/32) | closed | 旧基盤・Chapter 1（一覧スクリーニング） | Clean Chapter 1 repository for manuscript submission |
| [#33](https://github.com/zuizui0223/azami/pull/33) | closed | 旧基盤・Chapter 1（一覧スクリーニング） | Add Ch1 submission cleanup, trait-module, and niche analyses |
| [#34](https://github.com/zuizui0223/azami/pull/34) | closed | 旧基盤・Chapter 1（一覧スクリーニング） | Finalize two-axis species lability analysis and submission structure |
| [#35](https://github.com/zuizui0223/azami/pull/35) | closed | 旧基盤・Chapter 1（一覧スクリーニング） | Clean lability workflow and audit phylogenetic-signal feasibility |
| [#36](https://github.com/zuizui0223/azami/pull/36) | closed | 旧基盤・Chapter 1（一覧スクリーニング） | Run live molecular coverage audit and phylogenetic signal analysis |
| [#37](https://github.com/zuizui0223/azami/pull/37) | closed | 旧基盤・Chapter 1（一覧スクリーニング） | Add phylogenetic evidence robustness summary |
| [#38](https://github.com/zuizui0223/azami/pull/38) | closed | 旧基盤・Chapter 1（一覧スクリーニング） | Freeze final Chapter 1 claims, documentation and submission path |
| [#39](https://github.com/zuizui0223/azami/pull/39) | closed | 旧基盤・Chapter 1（一覧スクリーニング） | Align Chapter 1 entry points after final freeze |
| [#40](https://github.com/zuizui0223/azami/pull/40) | closed | 旧基盤・Chapter 1（一覧スクリーニング） | Result-led manuscript strategy |
| [#41](https://github.com/zuizui0223/azami/pull/41) | closed | 旧基盤・Chapter 1（一覧スクリーニング） | Integrate Cirsium evolutionary ecology into Chapter 1 discussion |
| [#42](https://github.com/zuizui0223/azami/pull/42) | closed | 旧基盤・Chapter 1（一覧スクリーニング） | Consolidate Chapter 1 analysis entry points and manuscript workspace |
| [#43](https://github.com/zuizui0223/azami/pull/43) | closed | 旧基盤・Chapter 1（一覧スクリーニング） | Draft Chapter 1 Introduction from structured literature review |
| [#44](https://github.com/zuizui0223/azami/pull/44) | closed | 旧基盤・Chapter 1（一覧スクリーニング） | Draft Chapter 1 Results from frozen repository evidence |
| [#45](https://github.com/zuizui0223/azami/pull/45) | closed | 旧基盤・Chapter 1（一覧スクリーニング） | Add Figure 1 measurement and detector audit infrastructure |
| [#46](https://github.com/zuizui0223/azami/pull/46) | closed | 旧基盤・Chapter 1（一覧スクリーニング） | Run Figure 1 and detector audits as a reproducible workflow |
| [#47](https://github.com/zuizui0223/azami/pull/47) | closed | 旧基盤・Chapter 1（一覧スクリーニング） | Freeze repository-grounded title, abstract and submission strategy |
| [#48](https://github.com/zuizui0223/azami/pull/48) | closed | 旧基盤・Chapter 1（一覧スクリーニング） | Add reproducible Chapter 1 taxonomic freeze audit |
| [#49](https://github.com/zuizui0223/azami/pull/49) | closed | 旧基盤・Chapter 1（一覧スクリーニング） | Add Chapter 1 residual spatial and broad-region robustness audit |
| [#50](https://github.com/zuizui0223/azami/pull/50) | closed | 旧基盤・Chapter 1（一覧スクリーニング） | Prepare frozen observation-level input for spatial robustness audit |
| [#51](https://github.com/zuizui0223/azami/pull/51) | closed | 旧基盤・Chapter 1（一覧スクリーニング） | Draft Chapter 1 Methods from frozen repository evidence |
| [#52](https://github.com/zuizui0223/azami/pull/52) | closed | 旧基盤・Chapter 1（一覧スクリーニング） | Package submission utilities and remove duplicated audit helpers |
| [#53](https://github.com/zuizui0223/azami/pull/53) | closed | 旧基盤・Chapter 1（一覧スクリーニング） | Complete Chapter 1 supervisor draft and add result figures |
| [#54](https://github.com/zuizui0223/azami/pull/54) | closed | 旧基盤・Chapter 1（一覧スクリーニング） | Replace confounded lability result and decompose nested image variance |
| [#55](https://github.com/zuizui0223/azami/pull/55) | closed | 旧基盤・Chapter 1（一覧スクリーニング） | Build leakage-free independent YOLO detector audit |
| [#56](https://github.com/zuizui0223/azami/pull/56) | closed | 旧基盤・Chapter 1（一覧スクリーニング） | Close remaining Chapter 1 submission diagnostics |
| [#57](https://github.com/zuizui0223/azami/pull/57) | closed | 旧基盤・Chapter 1（一覧スクリーニング） | Synchronize Chapter 1 continuous phenomics and EAzami handoff |
| [#58](https://github.com/zuizui0223/azami/pull/58) | closed | 旧基盤・Chapter 1（一覧スクリーニング） | Freeze Azami observation-only handoff to EAzami mechanisms |
| [#59](https://github.com/zuizui0223/azami/pull/59) | closed | 旧基盤・Chapter 1（一覧スクリーニング） | Refocus repository on Chapter 1 submission |
| [#60](https://github.com/zuizui0223/azami/pull/60) | closed | 旧基盤・Chapter 1（一覧スクリーニング） | Refocus repository on Chapter 1 submission and build Supplement |
| [#61](https://github.com/zuizui0223/azami/pull/61) | closed | 旧基盤・Chapter 1（一覧スクリーニング） | Complete frozen Chapter 1 Supplement tables |
| [#62](https://github.com/zuizui0223/azami/pull/62) | closed | 旧基盤・Chapter 1（一覧スクリーニング） | Restore the Azami to EAzami inference boundary |
| [#63](https://github.com/zuizui0223/azami/pull/63) | closed | 旧基盤・Chapter 1（一覧スクリーニング） | Freeze Azami observational boundary from EAzami mechanism reduction |
| [#64](https://github.com/zuizui0223/azami/pull/64) | closed | 旧基盤・Chapter 1（一覧スクリーニング） | Update Azami handoff to EAzami pattern-reduction v2 |
| [#65](https://github.com/zuizui0223/azami/pull/65) | closed | 旧基盤・Chapter 1（一覧スクリーニング） | Freeze reproducible Supplement figures S1-S5 |
| [#66](https://github.com/zuizui0223/azami/pull/66) | closed | 旧基盤・Chapter 1（一覧スクリーニング） | Strengthen ecological Discussion and reference integration |
| [#67](https://github.com/zuizui0223/azami/pull/67) | closed | 旧基盤・Chapter 1（一覧スクリーニング） | Strengthen Chapter 1 visual narrative and sampling diagnostics |
| [#68](https://github.com/zuizui0223/azami/pull/68) | closed | 旧基盤・Chapter 1（一覧スクリーニング） | Clarify Azami boundary with East Asian EAzami doctoral programme |
| [#69](https://github.com/zuizui0223/azami/pull/69) | closed | Part II関連候補（記述確認） | Add locked reviewer bias controls and narrow Chapter 1 claims |
| [#70](https://github.com/zuizui0223/azami/pull/70) | closed | 旧基盤・Chapter 1（一覧スクリーニング） | Superseded — continuous trait universe integrated through PR #71 and #72 |
| [#71](https://github.com/zuizui0223/azami/pull/71) | closed | 旧基盤・Chapter 1（一覧スクリーニング） | Run GEB v2 continuous trait geography and evidence grading |
| [#72](https://github.com/zuizui0223/azami/pull/72) | closed | 旧基盤・Chapter 1（一覧スクリーニング） | Resolve multilevel GEB v2 capitulum space and environmental structure |
| [#73](https://github.com/zuizui0223/azami/pull/73) | closed | 旧基盤・Chapter 1（一覧スクリーニング） | Harmonize EAzami direct colour proxies with production detector crops |
| [#74](https://github.com/zuizui0223/azami/pull/74) | closed | 旧基盤・Chapter 1（一覧スクリーニング） | Audit existing strict-spatial colour evidence for all 14 exact Japan38 concepts |
| [#75](https://github.com/zuizui0223/azami/pull/75) | closed | 旧基盤・Chapter 1（一覧スクリーニング） | Close Chapter 1 hypothesis recovery and synchronize the final narrative |
| [#76](https://github.com/zuizui0223/azami/pull/76) | closed | 旧基盤・Chapter 1（一覧スクリーニング） | Build the frozen GEB submission release |
| [#77](https://github.com/zuizui0223/azami/pull/77) | closed | 旧基盤・Chapter 1（一覧スクリーニング） | Export Japan38 bridge for all continuous capitulum traits |
| [#78](https://github.com/zuizui0223/azami/pull/78) | closed | 旧基盤・Chapter 1（一覧スクリーニング） | Separate GEB main/supp and clarify thistles as a rapid-radiation model system |
| [#79](https://github.com/zuizui0223/azami/pull/79) | closed | 旧基盤・Chapter 1（一覧スクリーニング） | Align GEB v2 figures, tables, and manuscript format |
| [#80](https://github.com/zuizui0223/azami/pull/80) | closed | 旧基盤・Chapter 1（一覧スクリーニング） | Resolve supervisor comments and strengthen Chapter 1 method audit |
| [#81](https://github.com/zuizui0223/azami/pull/81) | closed | 旧基盤・Chapter 1（一覧スクリーニング） | Prepublication content removed |
| [#82](https://github.com/zuizui0223/azami/pull/82) | closed | 旧基盤・Chapter 1（一覧スクリーニング） | Prepublication content removed |
| [#83](https://github.com/zuizui0223/azami/pull/83) | closed | 旧基盤・Chapter 1（一覧スクリーニング） | Prepublication content removed |
| [#84](https://github.com/zuizui0223/azami/pull/84) | closed | Part II関連候補（記述確認） | Repair Chapter 1 reproducibility pipeline after cleanup |
| [#86](https://github.com/zuizui0223/azami/pull/86) | closed | 旧基盤・Chapter 1（一覧スクリーニング） | Complete Chapter 1 recovery inventory and archive guardrails |
| [#87](https://github.com/zuizui0223/azami/pull/87) | closed | 旧基盤・Chapter 1（一覧スクリーニング） | Document audited Chapter 1 reproduction materials and Windows runbook |
| [#89](https://github.com/zuizui0223/azami/pull/89) | closed | 旧基盤・Chapter 1（一覧スクリーニング） | Define independent third-party Chapter 1 reproducibility |
| [#90](https://github.com/zuizui0223/azami/pull/90) | closed | 旧基盤・Chapter 1（一覧スクリーニング） | Record published Zenodo v1 pending anonymous verification |
| [#91](https://github.com/zuizui0223/azami/pull/91) | closed | 旧基盤・Chapter 1（一覧スクリーニング） | Close Zenodo anonymous redownload gate |
| [#92](https://github.com/zuizui0223/azami/pull/92) | closed | 旧基盤・Chapter 1（一覧スクリーニング） | ch1 v3: exploratory capitulum hypervolumes and phenotype distributions |
| [#93](https://github.com/zuizui0223/azami/pull/93) | closed | 旧基盤・Chapter 1（一覧スクリーニング） | ch1 v3: scale-dependent biological integration with frozen-v2 robustness anchors |
| [#94](https://github.com/zuizui0223/azami/pull/94) | closed | 旧基盤・Chapter 1（一覧スクリーニング） | ch1: environment-first continuous capitulum trait synthesis |
| [#95](https://github.com/zuizui0223/azami/pull/95) | closed | 旧基盤・Chapter 1（一覧スクリーニング） | Unify current reproduction and isolate historical implementations |
| [#96](https://github.com/zuizui0223/azami/pull/96) | closed | 旧基盤・Chapter 1（一覧スクリーニング） | Reproducible figure layout revisions |
| [#97](https://github.com/zuizui0223/azami/pull/97) | closed | 旧基盤・Chapter 1（一覧スクリーニング） | Freeze Chapter 1 at GEB-ready scope |
| [#99](https://github.com/zuizui0223/azami/pull/99) | closed | 旧基盤・Chapter 1（一覧スクリーニング） | Stage current Chapter 1 artifacts for durable release |
| [#100](https://github.com/zuizui0223/azami/pull/100) | closed | 旧基盤・Chapter 1（一覧スクリーニング） | Add fail-closed Chapter 1 release bundle builder |
| [#101](https://github.com/zuizui0223/azami/pull/101) | closed | 旧基盤・Chapter 1（一覧スクリーニング） | Add current scale-dependent integration main-figure recipe |
| [#102](https://github.com/zuizui0223/azami/pull/102) | closed | 旧基盤・Chapter 1（一覧スクリーニング） | Freeze current Chapter 1 figure roles |
| [#103](https://github.com/zuizui0223/azami/pull/103) | closed | 旧基盤・Chapter 1（一覧スクリーニング） | Fix scale-integration figure edge clipping |
| [#104](https://github.com/zuizui0223/azami/pull/104) | closed | 旧基盤・Chapter 1（一覧スクリーニング） | Require approved metadata for final Chapter 1 release |
| [#105](https://github.com/zuizui0223/azami/pull/105) | closed | 旧基盤・Chapter 1（一覧スクリーニング） | Add predeclared WCVP taxonomy sensitivity for Chapter 1 |
| [#106](https://github.com/zuizui0223/azami/pull/106) | closed | 旧基盤・Chapter 1（一覧スクリーニング） | Add GEB blinded-review submission audit |
| [#107](https://github.com/zuizui0223/azami/pull/107) | closed | 旧基盤・Chapter 1（一覧スクリーニング） | Record durable WCVP taxonomy sensitivity evidence |
| [#108](https://github.com/zuizui0223/azami/pull/108) | closed | 旧基盤・Chapter 1（一覧スクリーニング） | Freeze GEB word budget and SI numbering plan |
| [#109](https://github.com/zuizui0223/azami/pull/109) | closed | 旧基盤・Chapter 1（一覧スクリーニング） | TEMP: pack canonical SI figures for document assembly |
| [#110](https://github.com/zuizui0223/azami/pull/110) | closed | 旧基盤・Chapter 1（一覧スクリーニング） | Audit RV estimator validity for Chapter 1 scale contrast |
| [#111](https://github.com/zuizui0223/azami/pull/111) | closed | 旧基盤・Chapter 1（一覧スクリーニング） | Build anonymous Chapter 1 peer-review bundle |
| [#112](https://github.com/zuizui0223/azami/pull/112) | closed | 旧基盤・Chapter 1（一覧スクリーニング） | Clarify upstream-data boundary and current replay status |
| [#113](https://github.com/zuizui0223/azami/pull/113) | closed | 旧基盤・Chapter 1（一覧スクリーニング） | Freeze current release inputs and replay environment |
| [#114](https://github.com/zuizui0223/azami/pull/114) | closed | 旧基盤・Chapter 1（一覧スクリーニング） | Build current GEB figure surface for release |
| [#115](https://github.com/zuizui0223/azami/pull/115) | closed | 旧基盤・Chapter 1（一覧スクリーニング） | Build current Chapter 1 Zenodo staging bundle |
| [#116](https://github.com/zuizui0223/azami/pull/116) | closed | 旧基盤・Chapter 1（一覧スクリーニング） | Fix Zenodo staging workflow runner paths |
| [#117](https://github.com/zuizui0223/azami/pull/117) | closed | 旧基盤・Chapter 1（一覧スクリーニング） | Record assembled Chapter 1 Zenodo staging archive |
| [#118](https://github.com/zuizui0223/azami/pull/118) | closed | 旧基盤・Chapter 1（一覧スクリーニング） | Freeze latest main Zenodo staging identity |
| [#119](https://github.com/zuizui0223/azami/pull/119) | closed | 旧基盤・Chapter 1（一覧スクリーニング） | Record SI document QA and prepare Zenodo metadata |
| [#120](https://github.com/zuizui0223/azami/pull/120) | closed | 旧基盤・Chapter 1（一覧スクリーニング） | Exclude manuscripts from Chapter 1 Zenodo release |
| [#121](https://github.com/zuizui0223/azami/pull/121) | closed | 旧基盤・Chapter 1（一覧スクリーニング） | Record manuscript-free Chapter 1 Zenodo staging bundle |
| [#122](https://github.com/zuizui0223/azami/pull/122) | closed | 旧基盤・Chapter 1（一覧スクリーニング） | Make Chapter 1 Zenodo release analysis-data only |
| [#123](https://github.com/zuizui0223/azami/pull/123) | closed | 旧基盤・Chapter 1（一覧スクリーニング） | Record verified data-only Zenodo staging bundle |
| [#124](https://github.com/zuizui0223/azami/pull/124) | closed | 旧基盤・Chapter 1（一覧スクリーニング） | Build approved final data-only Zenodo candidate |
| [#125](https://github.com/zuizui0223/azami/pull/125) | closed | 旧基盤・Chapter 1（一覧スクリーニング） | Record release-ready Chapter 1 Zenodo data candidate |
| [#126](https://github.com/zuizui0223/azami/pull/126) | closed | 旧基盤・Chapter 1（一覧スクリーニング） | Add Chapter 1 Zenodo publication handoff |
| [#127](https://github.com/zuizui0223/azami/pull/127) | closed | 旧基盤・Chapter 1（一覧スクリーニング） | Publish Chapter 1 v3 data-only archive to Zenodo |
| [#128](https://github.com/zuizui0223/azami/pull/128) | closed | 旧基盤・Chapter 1（一覧スクリーニング） | Reuse existing Zenodo new-version draft |
| [#129](https://github.com/zuizui0223/azami/pull/129) | closed | 旧基盤・Chapter 1（一覧スクリーニング） | Reset only stale locked Zenodo v2-shaped draft |
| [#130](https://github.com/zuizui0223/azami/pull/130) | closed | 旧基盤・Chapter 1（一覧スクリーニング） | Accept Zenodo discard HTTP 204 |
| [#131](https://github.com/zuizui0223/azami/pull/131) | closed | 旧基盤・Chapter 1（一覧スクリーニング） | Use Zenodo deposition file delete endpoint |
| [#132](https://github.com/zuizui0223/azami/pull/132) | closed | 旧基盤・Chapter 1（一覧スクリーニング） | Diagnose Zenodo deposit write scope |
| [#133](https://github.com/zuizui0223/azami/pull/133) | closed | 旧基盤・Chapter 1（一覧スクリーニング） | Diagnose Zenodo new-version draft identity |
| [#134](https://github.com/zuizui0223/azami/pull/134) | closed | 旧基盤・Chapter 1（一覧スクリーニング） | Select only true unpublished Zenodo draft |
| [#135](https://github.com/zuizui0223/azami/pull/135) | closed | 旧基盤・Chapter 1（一覧スクリーニング） | Refetch full Zenodo draft before replacing files |
| [#136](https://github.com/zuizui0223/azami/pull/136) | closed | 旧基盤・Chapter 1（一覧スクリーニング） | Wait for Zenodo file transfer before publishing |
| [#137](https://github.com/zuizui0223/azami/pull/137) | closed | 旧基盤・Chapter 1（一覧スクリーニング） | Reuse verified Zenodo draft file across publish retries |
| [#138](https://github.com/zuizui0223/azami/pull/138) | closed | 旧基盤・Chapter 1（一覧スクリーニング） | Upload Chapter 1 v3 data through Zenodo bucket Files API |
| [#139](https://github.com/zuizui0223/azami/pull/139) | closed | 旧基盤・Chapter 1（一覧スクリーニング） | Diagnose Zenodo bucket transfer state |
| [#140](https://github.com/zuizui0223/azami/pull/140) | closed | 旧基盤・Chapter 1（一覧スクリーニング） | Harden Zenodo bucket transfer diagnostic |
| [#141](https://github.com/zuizui0223/azami/pull/141) | closed | 旧基盤・Chapter 1（一覧スクリーニング） | Remove stale incomplete Zenodo bucket heads before publish |
| [#142](https://github.com/zuizui0223/azami/pull/142) | closed | Part II関連候補（記述確認） | V3 reproducibility + native-first 27-endpoint handoff (upstream remeasurement paused) |
| [#143](https://github.com/zuizui0223/azami/pull/143) | closed | Part II関連候補（記述確認） | V4: within- and between-species environmental gradients of colour, orientation and head outline |
| [#144](https://github.com/zuizui0223/azami/pull/144) | open | Part II関連候補（記述確認） | V4: rain protection and capitulum orientation across space, introductions and phylogeny |
| [#145](https://github.com/zuizui0223/azami/pull/145) | open | Part II関連候補（記述確認） | Chapter 1: test climate-conditioned multitrait covariation without rewriting frozen claims |
| [#146](https://github.com/zuizui0223/azami/pull/146) | open | Part II関連候補（記述確認） | V4 FINAL S1–S2: freeze BIO18 four-variable Holm results and observable phenotype LEGO |
| [#147](https://github.com/zuizui0223/azami/pull/147) | closed | Part II関連候補（記述確認） | Manuscript: V4 frozen S1–S2 climatic associations and visible phenotypic modules |
| [#148](https://github.com/zuizui0223/azami/pull/148) | open | Part II関連候補（記述確認） | S2 source-real four-axis native–introduced niche and angle recheck (exploratory) |
| [#149](https://github.com/zuizui0223/azami/pull/149) | closed | Part II関連候補（記述確認） | Promote frozen V4 S1–S2 GEB manuscript to main; archive V3 without deleting science |
| [#150](https://github.com/zuizui0223/azami/pull/150) | closed | Part II関連候補（記述確認） | GEB S2: source-real BIO18 four-axis natural contrasts and native–introduced interpretation |
| [#151](https://github.com/zuizui0223/azami/pull/151) | closed | Part II関連候補（記述確認） | GEB: return to frozen Oct 24 V4 S1–S2; defer native–introduced precipitation niche comparison |
| [#152](https://github.com/zuizui0223/azami/pull/152) | closed | Part II関連候補（記述確認） | GEB: interpret S2 introduced-stratum colour signals using original native counterparts |
| [#153](https://github.com/zuizui0223/azami/pull/153) | closed | Part II関連候補（記述確認） | GEB S2: clarify native–introduced historical comparison and verify invasion-evolution literature |
| [#154](https://github.com/zuizui0223/azami/pull/154) | closed | Part II関連候補（記述確認） | GEB S2: document why exactly two species qualify for historical native–introduced comparisons |
| [#155](https://github.com/zuizui0223/azami/pull/155) | closed | Part II関連候補（記述確認） | GEB V4: three-part paper — global environment, native-introduced history, phenotypic integration |
| [#156](https://github.com/zuizui0223/azami/pull/156) | closed | Part II関連候補（記述確認） | GEB: minimal V3→V4 story update; connect ecological colour predictions and rebuild figure roles |
| [#157](https://github.com/zuizui0223/azami/pull/157) | closed | Part II関連候補（記述確認） | GEB: BIO18 image-angle as Part 2 main result; raw/BH/Holm and nonpassing slopes in SI |
| [#158](https://github.com/zuizui0223/azami/pull/158) | closed | Part II関連候補（記述確認） | GEB: evidence-graded pollinator landing, colour signals and seed-predator tradeoffs for Cirsium trait combinations |
| [#159](https://github.com/zuizui0223/azami/pull/159) | closed | Part II関連候補（記述確認） | GEB V4: global floral phenomics, climate-linked traits and local morphospace alignment |
| [#160](https://github.com/zuizui0223/azami/pull/160) | open | その他・主にPart I（一覧スクリーニング） | V4.1: geographic taxon turnover conditions the global BIO18–capitulum angle pattern |
| [#161](https://github.com/zuizui0223/azami/pull/161) | closed | Part II関連候補（記述確認） | V4 sensitivity: climate-only versus elevation on exactly matched S1/S2 photos |
| [#162](https://github.com/zuizui0223/azami/pull/162) | closed | Part II関連候補（記述確認） | H3c: compare annual, warm-quarter and five-axis climate analogues without elevation |
| [#163](https://github.com/zuizui0223/azami/pull/163) | closed | Part II関連候補（記述確認） | V4: refit S1/S2 all eight photographic traits with 3 vs 5 climate predictors, no elevation |
| [#164](https://github.com/zuizui0223/azami/pull/164) | closed | Part II関連候補（記述確認） | GEB: select climate-only BIO18/BIO01/RSDS and record corrected Results 3.2 |
| [#165](https://github.com/zuizui0223/azami/pull/165) | closed | Part II関連候補（記述確認） | Superseded: elevation-free 3-predictor GEB manuscript choice (see #166) |
| [#166](https://github.com/zuizui0223/azami/pull/166) | closed | 今回結果報告再読 | V4: compare elevation adjustment with BIO05×RSDS moderation on matched S1/S2 photos |
| [#167](https://github.com/zuizui0223/azami/pull/167) | open | その他・主にPart I（一覧スクリーニング） | V4 RF: stage 12→44 environmental predictors with protected raster provenance (manuscript frozen) |
| [#168](https://github.com/zuizui0223/azami/pull/168) | open | Part II関連候補（記述確認） | V4 photo QC: source-authenticated split-half geographic signal reliability (8 traits) |
| [#169](https://github.com/zuizui0223/azami/pull/169) | open | その他・主にPart I（一覧スクリーニング） | Species-mean RF variable discovery across all eight floral traits (exploratory) |
| [#170](https://github.com/zuizui0223/azami/pull/170) | open | 今回結果報告再読 | V4 S2 and H3c: section-specific original-source predictor comparisons |
| [#171](https://github.com/zuizui0223/azami/pull/171) | closed | Part II関連候補（記述確認） | [Archived, not merged] V5 exploratory climate/head overlap and BIO10 tests |
| [#172](https://github.com/zuizui0223/azami/pull/172) | closed | Part II関連候補（記述確認） | V5: 年平均気候の元の二部構成へ戻す（希少度・BIO10は本筋から除外） |
| [#173](https://github.com/zuizui0223/azami/pull/173) | open | Part II関連候補（記述確認） | V5 annual-climate manuscript: climatic capitulum resemblance and functional trait gradients |
| [#174](https://github.com/zuizui0223/azami/pull/174) | closed | その他・主にPart I（一覧スクリーニング） | V5: test within-1°-cell climate pixels vs capitulum angle and chroma |
| [#175](https://github.com/zuizui0223/azami/pull/175) | closed | Part II関連候補（記述確認） | Sync V14.3 four-result manuscript crosswalk and verified reproduction code |
| [#176](https://github.com/zuizui0223/azami/pull/176) | closed | Part II関連候補（記述確認） | Update README guides to V14.3 manuscript and verified reproducibility status |
| [#177](https://github.com/zuizui0223/azami/pull/177) | closed | Part II関連候補（記述確認） | Add verified V14.3 aggregate-evidence review candidate |
| [#178](https://github.com/zuizui0223/azami/pull/178) | open | Part II関連候補（記述確認） | V14.3 supervisor response: rainfall and geometry-guided phenotype redistribution |
| [#179](https://github.com/zuizui0223/azami/pull/179) | open | 今回結果報告再読 | Part II: native climate-periphery phenotype frequency comparison |
| [#180](https://github.com/zuizui0223/azami/pull/180) | open | Part II関連候補（記述確認） | V14.3: independent photo-pipeline validation pilot and remaining reference gates |
| [#181](https://github.com/zuizui0223/azami/pull/181) | open | その他・主にPart I（一覧スクリーニング） | Part I: test trait resemblance and divergence without a directional assumption |
| [#182](https://github.com/zuizui0223/azami/pull/182) | open | その他・主にPart I（一覧スクリーニング） | Part I: matched-cohort local variation versus regional trait means |
| [#183](https://github.com/zuizui0223/azami/pull/183) | open | Part II関連候補（記述確認） | Part II: full raw-observation climate–trait geometry and phenotype redistribution |
| [#184](https://github.com/zuizui0223/azami/pull/184) | open | Part II関連候補（記述確認） | V14.3: test opposite novel-climate directions without changing frozen results |
| [#185](https://github.com/zuizui0223/azami/pull/185) | open | その他・主にPart I（一覧スクリーニング） | V14.3: refine Part I workflow with unchanged scientific estimands |
| [#186](https://github.com/zuizui0223/azami/pull/186) | open | その他・主にPart I（一覧スクリーニング） | V14.3: equal-area regional coverage and authority-resolved taxonomy |
| [#187](https://github.com/zuizui0223/azami/pull/187) | open | その他・主にPart I（一覧スクリーニング） | V14.3: select one spatial support using taxon and observer coverage |
| [#188](https://github.com/zuizui0223/azami/pull/188) | open | その他・主にPart I（一覧スクリーニング） | V14.3: freeze the selected 8 km support and assess conditional uncertainty |
| [#189](https://github.com/zuizui0223/azami/pull/189) | open | その他・主にPart I（一覧スクリーニング） | V14.3: compare within-taxon and cross-sector distance effects directly |
| [#190](https://github.com/zuizui0223/azami/pull/190) | open | その他・主にPart I（一覧スクリーニング） | V18 R2: separate within-section and among-section climate associations |
| [#191](https://github.com/zuizui0223/azami/pull/191) | open | その他・主にPart I（一覧スクリーニング） | Purpose-first Part I: all 242 taxa without legacy pair or grid constraints |
| [#192](https://github.com/zuizui0223/azami/pull/192) | open | その他・主にPart I（一覧スクリーニング） | V18: matched common242 flowering-period climate sensitivity |
| [#193](https://github.com/zuizui0223/azami/pull/193) | open | その他・主にPart I（一覧スクリーニング） | V19: continuous Wendland phenotype distributions and mixture probability field |
| [#194](https://github.com/zuizui0223/azami/pull/194) | open | その他・主にPart I（一覧スクリーニング） | V14.3: climate-blind continuous phenotype field validation |
| [#195](https://github.com/zuizui0223/azami/pull/195) | open | その他・主にPart I（一覧スクリーニング） | V14.3: targeted wet-day exposure sensitivity for head orientation |
| [#196](https://github.com/zuizui0223/azami/pull/196) | open | その他・主にPart I（一覧スクリーニング） | V14.3: validate trait-specific spatial scales on fixed holdout |
| [#197](https://github.com/zuizui0223/azami/pull/197) | open | その他・主にPart I（一覧スクリーニング） | V14.3: continuous orientation probability and full climate collinearity audit |
| [#198](https://github.com/zuizui0223/azami/pull/198) | open | 今回結果報告再読 | Part II: climate–phenotype hypervolume decoupling and local repertoire redistribution |
| [#199](https://github.com/zuizui0223/azami/pull/199) | open | その他・主にPart I（一覧スクリーニング） | R1: authentic nuclear phylogeny audit of climate–trait distribution correspondence |
| [#200](https://github.com/zuizui0223/azami/pull/200) | open | その他・主にPart I（一覧スクリーニング） | R2: all three trait clines and coherent marginal phenotype frequencies |
| [#201](https://github.com/zuizui0223/azami/pull/201) | open | Part II関連候補（記述確認） | Manuscript: integrate purpose-first R1–R4 evidence and figures |
| [#202](https://github.com/zuizui0223/azami/pull/202) | open | その他・主にPart I（一覧スクリーニング） | R2: outcome-blind adaptive regional aggregation with reduced spatial projection |
| [#203](https://github.com/zuizui0223/azami/pull/203) | open | その他・主にPart I（一覧スクリーニング） | R2: matched regional support and observer-calibrated fixed kernel |
| [#204](https://github.com/zuizui0223/azami/pull/204) | open | その他・主にPart I（一覧スクリーニング） | R2: replicate regional slopes across globally disjoint observers without R1 pair gates |
| [#205](https://github.com/zuizui0223/azami/pull/205) | open | その他・主にPart I（一覧スクリーニング） | R1: dyadic distribution overlap with spatial, section and authentic phylogenetic covariance |
| [#206](https://github.com/zuizui0223/azami/pull/206) | open | その他・主にPart I（一覧スクリーニング） | R1 within taxa: regional climate and trait distributions with dyadic spatial and taxonomic slope covariance |
| [#207](https://github.com/zuizui0223/azami/pull/207) | closed | その他・主にPart I（一覧スクリーニング） | Adopt final V14.3 R2 only |
| [#208](https://github.com/zuizui0223/azami/pull/208) | closed | その他・主にPart I（一覧スクリーニング） | Complete adopted R2 Figure 3 and current documentation |
| [#209](https://github.com/zuizui0223/azami/pull/209) | open | その他・主にPart I（一覧スクリーニング） | R1: unified within/among regional overlap interaction and 242-to-78 support audit |
| [#210](https://github.com/zuizui0223/azami/pull/210) | open | その他・主にPart I（一覧スクリーニング） | R1: measurement and sparse-taxon support checks of adopted PR205/206 |
| [#211](https://github.com/zuizui0223/azami/pull/211) | closed | その他・主にPart I（一覧スクリーニング） | Adopt R1: hierarchical variation, climatic correspondence and frozen workflow |
| [#212](https://github.com/zuizui0223/azami/pull/212) | closed | その他・主にPart I（一覧スクリーニング） | Streamline adopted R1 supplement and focused replay |
| [#213](https://github.com/zuizui0223/azami/pull/213) | open | Part II関連候補（記述確認） | R4: match native and introduced climate displacement directions before comparing frequencies |
| [#214](https://github.com/zuizui0223/azami/pull/214) | open | Part II関連候補（記述確認） | R4: separate central frequency enrichment from continuous variance and tail magnitude |
| [#215](https://github.com/zuizui0223/azami/pull/215) | open | Part II関連候補（記述確認） | R4: audit measurement eligibility and missing-outcome sensitivity |
| [#216](https://github.com/zuizui0223/azami/pull/216) | open | Part II関連候補（記述確認） | R4: add continuous TPD on the fixed regional observation support |
| [#217](https://github.com/zuizui0223/azami/pull/217) | open | その他・主にPart I（一覧スクリーニング） | Part I: integrate adopted R1/R2 manuscript narrative |
| [#218](https://github.com/zuizui0223/azami/pull/218) | open | Part II関連候補（記述確認） | Part II: evaluate biogeographic discontinuity and independent pollinator data support |
| [#219](https://github.com/zuizui0223/azami/pull/219) | open | 今回結果報告再読 | Part II: equal-observer native geographic repertoire breadth transfer |
| [#220](https://github.com/zuizui0223/azami/pull/220) | open | 今回結果報告再読 | Part II: climate-associated floral distribution resemblance across disjunct introduced regions |
| [#221](https://github.com/zuizui0223/azami/pull/221) | open | 今回結果報告再読 | Part II: repeatability of signed phenotype redistribution across introduced destinations |
| [#222](https://github.com/zuizui0223/azami/pull/222) | open | 今回結果報告再読 | Part II: climate-blind spatial fields of floral trait frequencies and variation |
| [#223](https://github.com/zuizui0223/azami/pull/223) | open | 今回結果報告再読 | Part II: frequency-first region, annual/monthly climate and residual spatial fields |
| [#224](https://github.com/zuizui0223/azami/pull/224) | open | Part II関連候補（記述確認） | Part II: decompose full-range phenotype frequency shifts on two-sided environmental support |
| [#225](https://github.com/zuizui0223/azami/pull/225) | open | Part II関連候補（記述確認） | Part II: native-only continuous marked SDM and joint environmental–phenotype hypervolumes |
| [#226](https://github.com/zuizui0223/azami/pull/226) | open | Part II関連候補（記述確認） | Part II: empirical continuous marked SDM sensitivity on native climate support |
| [#227](https://github.com/zuizui0223/azami/pull/227) | open | Part II関連候補（記述確認） | Part II: compare continuous phenotypic distributions on identical coarsened climate weights |
| [#228](https://github.com/zuizui0223/azami/pull/228) | open | Part II関連候補（記述確認） | Part II: continuous phenotype-associated climate niche redundancy and complementarity |
| [#229](https://github.com/zuizui0223/azami/pull/229) | open | Part II関連候補（記述確認） | Part II: lock R3/R4 reporting, figures and supplementary evidence |
| [#230](https://github.com/zuizui0223/azami/pull/230) | open | Part II関連候補（記述確認） | Part II: reconstruct documented historical specimen geography |
| [#231](https://github.com/zuizui0223/azami/pull/231) | open | Part II関連候補（記述確認） | Manuscript: integrate R1–R4 around floral repertoire sharing and climatic displacement |
| [#232](https://github.com/zuizui0223/azami/pull/232) | open | Part II関連候補（記述確認） | Part II: test seasonal climate alignment at fixed locations and conditional record timing |
| [#233](https://github.com/zuizui0223/azami/pull/233) | open | その他・主にPart I（一覧スクリーニング） | Part I: match annual and observed-month climate axes across the native taxonomic hierarchy |
| [#234](https://github.com/zuizui0223/azami/pull/234) | open | Part II関連候補（記述確認） | Part II R4: calibrate signed phenotype redistribution against native regional variation |
| [#235](https://github.com/zuizui0223/azami/pull/235) | open | Part II関連候補（記述確認） | Part II: transfer the matched S1 seasonal hierarchy and test heldout within-cell responses |
| [#236](https://github.com/zuizui0223/azami/pull/236) | open | Part II関連候補（記述確認） | Research extension: distinguish ITV amount, structure and climatic occupancy |
| [#237](https://github.com/zuizui0223/azami/pull/237) | open | Part II関連候補（記述確認） | Part II: remove geographic cell boundaries using continuous seasonal spatial fields |
| [#238](https://github.com/zuizui0223/azami/pull/238) | open | その他・主にPart I（一覧スクリーニング） | Part I: continuous seasonal fields across the native taxonomic hierarchy |
| [#239](https://github.com/zuizui0223/azami/pull/239) | open | Part II関連候補（記述確認） | Part II: quantify signed seasonal responses and native–introduced contrasts |
| [#240](https://github.com/zuizui0223/azami/pull/240) | open | Part II関連候補（記述確認） | Part II: directly test seasonal climatic contribution to low-chroma frequency |
| [#241](https://github.com/zuizui0223/azami/pull/241) | open | Part II関連候補（記述確認） | Part II R4: localize phenotype redistribution in shared versus excess climate mass |
| [#242](https://github.com/zuizui0223/azami/pull/242) | open | Part II関連候補（記述確認） | Part II: test founder-source sampling compatibility with observed phenotype redistribution |
| [#243](https://github.com/zuizui0223/azami/pull/243) | open | Part II関連候補（記述確認） | Part II: test native climate-conditional frequency transport with missing-mass bounds |
| [#244](https://github.com/zuizui0223/azami/pull/244) | open | Part II関連候補（記述確認） | Audit European source-mixture compatibility in North American C. arvense |
| [#245](https://github.com/zuizui0223/azami/pull/245) | open | Part II関連候補（記述確認） | Part II: transport climate-conditional floral frequencies under historical source-geography scenarios |
| [#246](https://github.com/zuizui0223/azami/pull/246) | open | 今回結果報告再読 | JTNM v0.1: identify nonlinear trait–climate coupling and conditional niche reorganization |
| [#247](https://github.com/zuizui0223/azami/pull/247) | open | Part II関連候補（記述確認） | Part II: distinguish angle contraction from source-mixture compatibility |
| [#248](https://github.com/zuizui0223/azami/pull/248) | open | Part II関連候補（記述確認） | Part II: replicate native conditional frequency contrasts across disjoint observer halves |
| [#249](https://github.com/zuizui0223/azami/pull/249) | open | Part II関連候補（記述確認） | Part II: bound CV conditional climate–trait structure over arbitrary native donor mixtures |
| [#250](https://github.com/zuizui0223/azami/pull/250) | open | Part II関連候補（記述確認） | Part II: distinguish phenotype-frequency composition from conditional climate breadth |
| [#251](https://github.com/zuizui0223/azami/pull/251) | open | Part II関連候補（記述確認） | Part II: test fixed phenotype categories and statewise climatic breadth without soft trait smoothing |
| [#252](https://github.com/zuizui0223/azami/pull/252) | open | Part II関連候補（記述確認） | Part II: decompose conditional climatic breadth within and among geographic regions |
| [#253](https://github.com/zuizui0223/azami/pull/253) | open | Part II関連候補（記述確認） | Part II: separate within-region from between-region climate breadth of fixed floral phenotypes |
| [#254](https://github.com/zuizui0223/azami/pull/254) | open | Part II関連候補（記述確認） | Part II: recover exact climate PCA basis and original-variable geographic covariance |
| [#255](https://github.com/zuizui0223/azami/pull/255) | open | Part II関連候補（記述確認） | Part II: attribute geographic climatic breadth to the five original climate variables |
| [#256](https://github.com/zuizui0223/azami/pull/256) | open | Part II関連候補（記述確認） | Part II: distinguish directional precipitation-seasonality shifts and regional contributions |
| [#257](https://github.com/zuizui0223/azami/pull/257) | open | Part II関連候補（記述確認） | Part II: audit angle contraction under matched archived photo and head counts |
| [#258](https://github.com/zuizui0223/azami/pull/258) | open | Part II関連候補（記述確認） | Part II: test whether the occupied BIO15 distribution accounts for floral frequency redistribution |
| [#259](https://github.com/zuizui0223/azami/pull/259) | open | Part II関連候補（記述確認） | Part II: test full five-variable climate and coarsened availability sensitivity |
| [#260](https://github.com/zuizui0223/azami/pull/260) | open | Part II関連候補（記述確認） | Part II: bound common phenotype sorting under missing climate support |
| [#261](https://github.com/zuizui0223/azami/pull/261) | open | Part II関連候補（記述確認） | Part II: quantify floral sorting direction across signed climatic displacement and tail occupation |
| [#262](https://github.com/zuizui0223/azami/pull/262) | open | Part II関連候補（記述確認） | Part II: audit archived phenology annotation support and chroma composition |
| [#263](https://github.com/zuizui0223/azami/pull/263) | open | その他・主にPart I（一覧スクリーニング） | Part I: test precipitation amount × seasonality with fixed regional support |
| [#264](https://github.com/zuizui0223/azami/pull/264) | open | その他・主にPart I（一覧スクリーニング） | Part I: distinguish within-taxon and among-taxon precipitation moderation in V18 |
| [#265](https://github.com/zuizui0223/azami/pull/265) | open | その他・主にPart I（一覧スクリーニング） | Part I: resolve exact within-taxon precipitation interaction components |
| [#266](https://github.com/zuizui0223/azami/pull/266) | open | その他・主にPart I（一覧スクリーニング） | Part I: test robustness of cross-level precipitation moderation of chroma |
| [#267](https://github.com/zuizui0223/azami/pull/267) | open | その他・主にPart I（一覧スクリーニング） | Part I R2: directly add precipitation amount × seasonality as sixth predictor |
| [#268](https://github.com/zuizui0223/azami/pull/268) | open | その他・主にPart I（一覧スクリーニング） | Part I R2: add three-month climatic water deficit to the matched six-predictor model |
| [#269](https://github.com/zuizui0223/azami/pull/269) | open | その他・主にPart I（一覧スクリーニング） | Part I R2: separate annual climatic deficit and seasonal observation-window deviation |
