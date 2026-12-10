# Part II — direct within-phenotype niche extent comparison
2026-12-10 JST. Author continues Part II only. Reopened exact original PR228 source at e40db40007525d3736de13519f8f9a964f8d5c3e, especially prepare(), half_weight(), geometry(). The eight phenotype anchors are sampled once from native weighted records, then reused in both ranges and halves; climate and trait scales are fixed on native block-weighted observations. Consequently absolute conditional HDR volume estimates are comparable across ranges within each species. No new raw-data access or modification of the blocked v0.3 workflow. 
## Verified execution
Original PR228 ZIPs 16364883274 (CA, SHA256 fbaa45d2d75838adc94c1170ef7c4371c5683456a2cd158d77e97cfe2522db6c) and 16365221121 (CV, SHA256 6c23d3d39c8289a692f70cf1e2690a6d317ef0ab3e2f4e9df62a9f1c9f0eb1fe), hashes and all 16 CRCs pass. Original 161089 records (160758 within original supported blocks). All 68 HDR rows and 64 arm-specific anchor-support rows checked, original MC and ESS gates retained. Exact locally executed module Git blob 11fb22730d9aadcb6b7715e88d1fe1fa019bafc8 equals commit 4ca2f76b. 32 paired support rows including unsupported anchors, 48 cross-MC ratios, four half summaries. Same-composition synthetic check and original probability, volume and identity checks pass. 
## Results
Climate is five-dimensional, native standardized, fixed original kernel and 95% HDR estimator. For each shared eligible anchor, compare introduced comparison_volume/native comparison_volume after averaging the original two numerical replicates in each range. Also cross all 2x2 MC combinations; these are numerical robustness checks, NOT biological replicates or confidence intervals. Same-composition weighted ratio = sum_t min(p_N,p_I) V_I(t) / sum_t min(p_N,p_I) V_N(t) over supported anchors. This is a ratio of weighted averages of conditional HDR volumes, not the HDR volume of a reweighted mixture. Reference marginal ratio uses the same anchor weights on the original repeated Monte Carlo whole-range volumes. All counts retain both original disjoint observer halves.
|Species|Half|Both eligible anchors / 8|Common mass supported (fraction of total common phenotype mass)|Weighted conditional ratio|Marginal ratio|Relative ratio|All-MC-increase anchors|
|---|---:|---:|---:|---:|---:|---:|---:|
|CA|0|1|.279567|1.093513|.877618|1.246001|1|
|CA|1|1|.256510|1.043660|.883728|1.180974|0|
|CV|0|5|.897147|1.831565|1.799360|1.017898|5|
|CV|1|5|.897253|1.911622|1.957074|.976775|5|
CV all five supported anchors increase in both halves and all 40 cross-MC combinations (ratio range 1.576276–2.086787); common supported mass before normalization .866059/.855914. Ratios after MC averaging per anchor and half:
|Anchor|Half0|Half1|
|---|---:|---:|
|0|1.731749|1.887685|
|1|1.829618|2.004104|
|5|1.833944|1.915188|
|6|1.853964|1.913617|
|7|1.883831|1.828119|
CA only anchor0 shared; mean ratio positive but half1 cross-MC range includes <1, and coverage is low. Do not generalize CA conditional extent expansion. CV conditional extent changes approximately track the marginal extent ratio; no evidence from these ratios of extra proportional broadening beyond the range-level change. No formal equivalence test.
## Connection and limits
This is a distinct retrospective comparison of existing PR228 estimates, not new observation-level fitting, new independent study, an inference of individual/physiological tolerance or adaptation, or an availability-standardized result. Observer halves share native scales and anchor definitions; block-weighted sampled geographical distributions differ across ranges. Anchor overlap, kernel smoothing and image-proxy uncertainty remain. Integrate with prior v0.2 common-availability variance decomposition (CV breadth trace ratio 1.3064–1.4799; >99% increment within soft phenotype states) and D1 common-availability plus trait-frequency matched HDR volume increase (CV 6.76–7.55%). These differ in dimension, reference, weighting and breadth functional; do not combine numerical magnitudes as a single effect or claim the 1.83–1.91 ratio persists after availability adjustment. Jointly they support the descriptive hypothesis of broad niche reorganization across existing floral repertoires, particularly CV. CA shows displacement without established general within-phenotype volume expansion. Direct hard-state v0.3 common-availability estimates remain blocked by HTTP403, not silently replaced. No Part I, main, manuscript edits, or further predictor search.
Reproduce: python analysis/v5/jtnm_anchor_breadth.py --ca ORIGINAL_CA_ZIP --cv ORIGINAL_CV_ZIP --out OUTPUT_DIR.
