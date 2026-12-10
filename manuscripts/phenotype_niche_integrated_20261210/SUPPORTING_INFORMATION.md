# Supporting Information — shared floral phenotypic repertoires across climatic displacement in thistles

Author-review working supplement, 10 December 2026. Companion to [MANUSCRIPT_EN.md](MANUSCRIPT_EN.md) and [FIGURES_AND_EVIDENCE.md](FIGURES_AND_EVIDENCE.md). This supplement organizes the existing results by scientific estimand, not by successive versions of the analysis. It does not replace the original formatted SI or the frozen reporting decisions in PR217, PR218 and PR229. Numerical values below are transcribed from the pinned source records; no new model fit, hypothesis test or independent reproduction is claimed. Source artifacts and their previous verification receipts remain controlling.

## S1. Source observations, measurement and ascertainment

### S1.1 Observation units and source selection

The authenticated source metadata contained 1,122,854 photo links associated with 665,115 distinct observation IDs and 350 original source names. Source taxonomic resolution and geographic status were assigned using the original WCVP/TDWG authority snapshot. Usable non-obscured coordinates, explicit wild status and resolved native or introduced regional distributions were required for the corresponding analyses. Records with ambiguous range status were not assigned a range by inference. These are source-record counts, not a census of individuals, accepted species or photographed flowering heads.

The archived observation-level measurement table contains 406,582 distinct observation IDs. The native pre-trait-screen roster contained 313,350 observations. The focal wild roster comprised 297,622 observations of the two focal taxa. The original species selection audit examined coverage separately in each range. Seven of the 350 original source names had usable native and explicitly introduced status; only *C. arvense* and *C. vulgare* met the original gate of at least 100 assessable angle records, 15 occupied spatial cells and ten photographers per range. These two taxa had been identified before the full-source coverage audit. This is retrospective verification of feasibility, not prospective preregistration or a randomized species sample.

| Analysis unit or cohort | CA native | CA introduced | CV native | CV introduced | Interpretation |
|---|---:|---:|---:|---:|---|
| Focal all-wild source | 78,646 | 70,964 | 62,368 | 85,644 | 297,622 observations before trait screening |
| A–D2 complete raw cohort | 45,875 | 40,577 | 30,560 | 44,077 | 161,089 observations; each ID counted once per cohort |
| Historical observer/cell-deduplicated complete records | 18,505 | 22,269 | 13,115 | 25,532 | Earlier analysis, not current raw denominator |
| Historical 1° complete-trait cells | 1,366 | 860 | 1,113 | 1,139 | Input units for original stock R hypervolume |

Part I comprises 157,822 complete observations representing 242 accepted taxon concepts. Its native observations overlap Part II; sample sizes across parts must not be added. Part I R1 uses observations and local continuous-coordinate neighbourhoods, whereas R2 uses taxon-cell medians: 63 taxa, 153,843 records and 7,117 taxon-cells at 1°, and 31 taxa, 132,998 records and 814 taxon-cells at 5°. The historical 144,178-record observer/cell-deduplicated climate reference is retained for source/label replay only; it does not replace the complete raw cohort.

### S1.2 Image-defined measurements

Candidate capitula were localized using YOLO. Subsequent colour and geometry algorithms, not the object detector itself, produced continuous trait measures. The three archived measures used in the primary analyses are:

| Domain | Image-level definition | Interpretation and limitations |
|---|---|---|
| Presentation | Foreground principal axis oriented toward floral pixels; angle relative to image vertical after available EXIF correction, 0° up, 90° horizontal, 180° down | Projected presentation, not gravity-calibrated posture |
| Colour | Median of sqrt(a*²+b*²) over selected floral-mask pixels. OpenCV encoded a,b channels are centred by subtracting 128. Red–magenta mask is used when this colour class dominates; otherwise use union of floral masks | Visible photographed chroma, not calibrated reflectance, pigment amount or pollinator vision |
| Outline | Foreground body isolated by morphological opening/closing and central-component selection, then rotated using PCA; height divided by width of the nonzero-mask bounding box | Projected outline, not eigenvalue ratio, physical dimensions or camera-independent shape |

The archived head measurement pipeline combines original and horizontally mirrored measurements; the retained records are domain-specific summaries of eligible detected heads. An earlier aggregation script groups by observation ID, photo ID, taxon and location. That intermediate photographic-record unit must not be confused with the later observation-ID-level archive used for the current analyses. The original focal-species Methods and the CV chroma replay document medians over eligible detected heads across contributing photos. The current analyses read the authenticated one-row-per-observation measurement archive, join by unique observation ID and reuse its archived trait values. They do not recompute head detection or measurement for each of the three axes from original images. The exact all-axis head-contributor reaggregation has not been independently replayed here. Different heads can contribute to different domains, and even a one-photo observation can contain multiple heads.

The native reconstruction uses positive original usable-head counts, finite measurements and angle in [0°,180°], followed by the complete-climate screen. The Part II loader retains the three raw archived median columns for historical climate-reference replays and additionally creates domain-gated scan columns using positive usable-head counts and finite measurements; the final raw joint cohort requires finite three-axis scan traits and climate values, with angle restricted to [0°,180°]. The exact 161,089 cohort and original climate labels were checked in the source runs. This distinction matters when reading older ungated and deduplicated outputs.

### S1.3 What the image audits establish

| Existing audit | Observed result | Scope |
|---|---|---|
| Mirroring, 6,626 detected heads | Usable fractions colour 87.2%, outline 80.4%, orientation 69.2%; post-QC angle discrepancy 95th percentile 4.67° | Technical repeatability, not accuracy against true floral posture |
| Perturbations, 100 detected heads from 100 source-assigned taxa | 5% bounding-box shift: angle Spearman rho 0.758, 95th-percentile discrepancy 54.1°; half-resolution outline rho approximately 0.69 | Sensitivity to image perturbation; distinct sample |
| Historical CV archived chroma aggregation | 104,860 observation medians recovered to within 10^-13 C* and matching missingness | Numerical reaggregation, not tissue validity |
| Stratified CV image pilot | 12 observations, 24 original photographs, 56 detected heads; 24 heads assessable for floret interior; patch-minus-archive median +7.34 C*, median absolute difference 8.07 C* | Small historical matched-contrast sample; readers saw disjoint images, no agreement estimate or population error rate |
| R1 measurement-support audit | Observer-disjoint regional median correlations at 1°/5°: chroma .230/.398, angle .079/.025, outline .015/-.077 | Regional repeatability, not paired head calibration |
| Prior R4 eligibility audit | Arbitrary missing-outcome bounds include zero; adding chroma-only eligible records preserves some historical CV low-tail direction | Does not resolve measurement error or missingness of all flowering records |

The CV image pilot included 10 pappus-bearing heads, nine buds/closed or senescent heads/involucres, seven ambiguous/clipped targets and six low-resolution detections among the 32 unassessable heads. Only one of the 12 observations had all contributing heads assessable. The pilot is therefore not a representative validation of the present A–D2 sample. Repeating a numerical measurement may reproduce an inappropriate mask. We retain the original measurements and limitations rather than infer corrected colour values from this sample. Sex/stage, calibrated spectra, gravity-referenced orientation and matched head-level anatomy remain unresolved. The archived photo-link readiness work does not constitute independent biological annotation.

### S1.4 Environmental sources and reproducibility

The original climate rasters have 30 arc-second pixels. The four bioclimatic layers carry CHELSA v2.1 1981–2010 metadata; RSDS has only an area tag in the archived raster metadata and is pinned by the original source checksum. Its complete product metadata should be restored for the final citation. The five primary layers are BIO1, BIO4, BIO12, BIO15 and mean surface shortwave radiation. Source pixel values are decoded with archived scale/offset and nodata metadata; the 0.5-degree area quadrature used for background estimation is distinct from raster resolution and from observation aggregation. WorldClim 2.1 monthly normal rasters at 10 arc-minutes provide precipitation and radiation for the observation month and maximum temperature for the preceding month (December for a January observation). These are monthly climatological descriptors, not the weather experienced on the observation date. Historical annual labels and regional climate comparisons use their original scales; the A–D1 annual three-dimensional PCA is fitted in the complete native record scale, and B/D2 validation uses training-only scales as specified in the primary analysis.

Sources: https://github.com/zuizui0223/azami/blob/d523fcced3380f5dcecb3754ceef0f2ff2266a18/manuscripts/v4_s1_s2_frozen_20261025/SI_PHOTOGRAPHIC_TRAIT_MEASUREMENT_DEFINITIONS_20261029.md; https://github.com/zuizui0223/azami/blob/d523fcced3380f5dcecb3754ceef0f2ff2266a18/manuscripts/v5_two_part_20261126/V10_SUPPORTING_INFORMATION.md (A1–A2); https://github.com/zuizui0223/azami/blob/d523fcced3380f5dcecb3754ceef0f2ff2266a18/analysis/ch1/image_to_trait_automated_technical_audit_summary.json; https://github.com/zuizui0223/azami/blob/d523fcced3380f5dcecb3754ceef0f2ff2266a18/legacy/ch1_global/v2/52_measure_primary_traits_continuous.py, https://github.com/zuizui0223/azami/blob/d523fcced3380f5dcecb3754ceef0f2ff2266a18/legacy/ch1_global/v2/53_aggregate_primary_trait_continuous.py, https://github.com/zuizui0223/azami/blob/d523fcced3380f5dcecb3754ceef0f2ff2266a18/legacy/ch1_global/v2/56_run_primary_traits_continuous_v2.py; https://github.com/zuizui0223/azami/blob/d523fcced3380f5dcecb3754ceef0f2ff2266a18/analysis/v5/v143_part1_restore_native.py; https://github.com/zuizui0223/azami/blob/77d99f43814a06bb66bbc1607868893005ddfef7/analysis/v5/phenotype_three_axis.py, https://github.com/zuizui0223/azami/blob/77d99f43814a06bb66bbc1607868893005ddfef7/analysis/v5/v143_part2_raw_observations.py, https://github.com/zuizui0223/azami/blob/77d99f43814a06bb66bbc1607868893005ddfef7/analysis/v5/part2_bee_discontinuity_transfer.py (cohort); https://github.com/zuizui0223/azami/blob/d523fcced3380f5dcecb3754ceef0f2ff2266a18/analysis/v4/environment_source_metadata.json; https://github.com/zuizui0223/azami/blob/77d99f43814a06bb66bbc1607868893005ddfef7/analysis/v5/seasonal_exposure.py; https://github.com/zuizui0223/azami/blob/d523fcced3380f5dcecb3754ceef0f2ff2266a18/manuscripts/v4_s1_s2_frozen_20261025/S2_SELECTION_RATIONALE_20261025.md; [PR215](https://github.com/zuizui0223/azami/pull/215).

## S2. Native-range hierarchy and trait-specific associations (R1–R2)

The adopted R1 source defines common equal-taxon scaling, covariance trace partition, Gaussian feature-space KDE, the dyadic working models and their dependence structures. The primary between-taxon association uses 29,161 unordered taxon pairs; the within-taxon regional analysis retains 78 taxa and 103,962 non-overlapping-support pairs after graph and slope-identification gates. These pair counts are not independent sample sizes. The two coefficient scales are not a direct test of a hierarchy contrast.

| R1 result | Estimate | Interval or disposition |
|---|---:|---|
| Within-taxon trace fraction | .705 | taxon-resampling .666–.742 |
| Among-taxon density overlap association | .037184 | conditional deletion .019746–.054621 |
| Among-taxon, outline omitted | .044043 | .022776–.065309 |
| Among at least 40 records/taxon, 81 taxa | .034072 | −.007229–.075373 |
| Within-taxon regional density overlap association | .022541 | −.072680–.117762 |
| Within-taxon, outline omitted | .027606 | −.057503–.112716 |

Retain the full HDR and nuclear-tree panel results, including incomplete deletion intervals, and the source observation-deletion sensitivity. The earlier climate-breadth–phenotype-breadth analysis of 63/31 taxa and conditional covariance analysis did not resolve the proposed breadth or covariance relationships. They are distinct exploratory estimates, not contrary replications of the R1 affinity coefficient.

R2 retains all 30 original grain-by-trait-by-climate coefficients, original bootstrap intervals, Matérn conditional pointwise intervals, and original Holm30 assessment. For the 1° primary grain, annual precipitation–angle coefficient +.117065, radiation–angle −.190036, and precipitation seasonality–chroma +.205943. At 5°, respective coefficients +.182860, −.045034 and +.226287. Five of the 30 conditional intervals exclude zero; none of the original Holm-adjusted tests did. Geographic deletions attenuate the rainfall signal. The Matérn conditional replay does not imply that the unrestricted full refit met the original equivalence tolerance. Retain the full table, not only these focal directions.

Controlling sources: [R1 full text](https://github.com/zuizui0223/azami/blob/1d033be6433087f351a61abba470b4ad5b42d1cb/manuscripts/r1_adopted_20261209/R1_TEXT.md), [R1 supplement](https://github.com/zuizui0223/azami/blob/1d033be6433087f351a61abba470b4ad5b42d1cb/manuscripts/r1_adopted_20261209/R1_SUPPLEMENT.md), [measurement sensitivity](https://github.com/zuizui0223/azami/blob/1d033be6433087f351a61abba470b4ad5b42d1cb/analysis/v5/results/r1_measurement_support_validation/RESULTS_20261209.md), [R2 full methods and coefficient table](https://github.com/zuizui0223/azami/blob/1d033be6433087f351a61abba470b4ad5b42d1cb/manuscripts/v5_two_part_20261126/V143_R2_COMPACT_METHODS_RESULTS.md), [earlier breadth](https://github.com/zuizui0223/azami/blob/d523fcced3380f5dcecb3754ceef0f2ff2266a18/manuscripts/v4_s1_s2_frozen_20261025/SI_H3_CLIMATE_MORPHOSPACE_BREADTH_20261029.md), [earlier covariance](https://github.com/zuizui0223/azami/blob/d523fcced3380f5dcecb3754ceef0f2ff2266a18/manuscripts/v4_s1_s2_frozen_20261025/SI_H3_ENVIRONMENT_MODERATED_TRAIT_COVARIANCE_20261029.md).

## S3. Range-wide and multiscale distribution comparison (R3)

### S3.1 Distinct probability and geometry measures

Let p and q be normalized densities on the same standardized feature lattice. The overlap O=sum min(p,q) equals 1−TV, where TV=0.5 sum |p−q|. A 95% highest-density region (HDR) is a density-thresholded set containing at least 95% probability mass; ties at its boundary are retained. Report the geometric intersection divided by each endpoint's volume separately, union-normalized Jaccard, volume ratio and probability mass in the opposite HDR. The numerical feature lattice (step .25; trilinear deposition; Gaussian h=.5, truncation four SD) is not a geographic grid. Full raw record and observer weights retain all original centers; four fixed draws of 16 distinct observers per endpoint test depth sensitivity. All sampled records are shared across the compared spaces within each draw.

| Species | Space | O record | O observer | O depth16 | Recipient/reference HDR volume (record) | Recipient HDR shared fraction |
|---|---|---:|---:|---:|---:|---:|
| CA | annual3 | .248017 | .247749 | .219299 | .964086 | .507078 |
| CA | observation-month3 | .504267 | .471237 | .436131 | 1.106049 | .673177 |
| CA | phenotype3 | .954772 | .953000 | .547826 | .887858 | 1.000000 |
| CV | annual3 | .380468 | .380034 | .269066 | 1.729074 | .378975 |
| CV | observation-month3 | .496316 | .481996 | .351499 | 1.300991 | .592878 |
| CV | phenotype3 | .937607 | .947698 | .537101 | 1.019272 | .948377 |

The five-dimensional annual overlap sensitivity uses numerical Monte Carlo integration rather than the 3D lattice and cannot be interpreted as a difference caused by dimensionality alone. Regional analyses retain the complete eligible global dataset: whole range, hemisphere, TDWG1 and TDWG3. The identical depth-supported roster comprises 138 introduced scale-specific comparisons (2/4/8/124) and 77 native leave-region-out comparisons; levels and references overlap. All 124 introduced TDWG3 comparisons in that roster show trait overlap above both environmental overlaps under full and depth-balanced weights. The four fixed draws are not bootstrap confidence intervals.

### S3.2 Historical climatic context and geometry

The former annual-core-exterior sample (CA10,182/CV13,536 raw observations) was selected for its location outside a background-corrected native annual climate high-density core. It is not identical to the unselected R3 comparison. The exact stock R hypervolume 3.1.7 analyses on 1° medians, the raw R pilot with reduced stochastic budget, the numerical HDRs, and TPD estimates answer different questions. Raw R directional trait-volume sharing for core-exterior observations was .978014/.973947; original cell-median estimates .983080/.815296 with their original intervals. Neither pair is the whole-cohort density overlap. Original cell-median bootstrap intervals do not apply to raw R estimates. In the separate regional ecospat 200-km background classification, 10,070/10,182 CA and 12,175/13,536 CV core-exterior observations fell in Stability. A core boundary, analogue support, niche expansion and physiological tolerance must not be used as interchangeable concepts. Full-WCVP background sensitivity and Expansion/Pioneering support failures remain part of the evidence.

Sources: [A results](https://github.com/zuizui0223/azami/blob/77d99f43814a06bb66bbc1607868893005ddfef7/analysis/v5/PART2_UNCONDITIONED_NICHE_PHENOTYPE_RESULTS_20261210.md), [A bidirectional HDR](https://github.com/zuizui0223/azami/blob/77d99f43814a06bb66bbc1607868893005ddfef7/analysis/v5/PART2_UNCONDITIONED_BIDIRECTIONAL_HDR_CHECKPOINT_20261210.md), [C global roster](GLOBAL_SPATIOTEMPORAL_EVIDENCE_20261210.md), [original R3/R4 evidence and reporting lock PR198](https://github.com/zuizui0223/azami/pull/198), [raw stock R result](https://github.com/zuizui0223/azami/blob/d0068448c9bd605abf6be841974938023559e113/analysis/v5/PART2_RAW_R_HYPERVOLUME_RESULTS_20261210.md), [regional observation comparison PR216](https://github.com/zuizui0223/azami/pull/216), [parallel manuscript lock PR229](https://github.com/zuizui0223/azami/pull/229).

## S4. Conditional occupancy, exact composition standardization and prediction (R4)

### S4.1 Conditional variance and shared phenotype mass

For a range's empirical weighted joint distribution, let each observation have weight w_i, climate E_i and phenotype T_i. Product kernels on the original feature-space lattices define

P_r(e,t) = sum_i w_i k_E(e|E_i) k_T(t|T_i).

Each kernel sums to one; the climate and phenotype marginals reproduce the separate original KDEs. B conditions climate moments on the noisy phenotype lattice coordinate Z, not on a hard biological morph. For each climate dimension, with centred x_i=E_i−mu, define p(z)=sum_i w_i k_T(z|T_i), M1(z)=sum_i w_i k_T(z|T_i)x_i and M2(z)=sum_i w_i k_T(z|T_i)x_i². Then between=sum_z M1(z)²/p(z), within=sum_z[M2(z)−M1(z)²/p(z)] over positive mass, with total=within+between. Summing over climate axes gives the trace identity. This estimates variation of conditional means at a fixed kernel resolution, not all conditional dependence.

| Species/range | Annual5 between fraction, record / observer | Observation-month3 between fraction, record / observer |
|---|---:|---:|
| CA native | .005877/.005628 | .019139/.020121 |
| CA introduced | .002654/.003396 | .012657/.012690 |
| CV native | .006628/.005314 | .049323/.030796 |
| CV introduced | .006541/.007262 | .027820/.024009 |

For C, m(t)=min(p_N(t),p_I(t)) and alpha=sum m. The standardized joint is P_r*(e,t)=P_r(e,t)m(t)/(alpha p_r(t)) on positive p_r(t), zero otherwise. Both standardized phenotype marginals equal m/alpha. The climate marginal can be computed by the transpose of trilinear deposition after symmetric Gaussian smoothing of the multiplier m/p_r, giving u_i=sum_t k_T(t|T_i)m(t)/p_r(t). The environmental marginal then uses weights w_i u_i/alpha. This is not an assertion that the unsmoothed trait centers are balanced exactly. With the complementary residual marginal h_r, p_r(e)=alpha q_r(e)+(1−alpha)h_r(e). The triangle inequality gives TV(p_N,p_I) ≤ alpha TV(q_N,q_I)+(1−alpha), hence TV(q_N,q_I) ≥ max(0,1−O_E/alpha). A common conditional environment kernel also implies TV_E≤TV_T. Bounds are mathematical properties of the estimated densities, not inferential confidence bounds.

| Species / weight | Common phenotype mass | Annual raw → matched TV | Monthly-context raw → matched TV |
|---|---:|---:|---:|
| CA record | .954772 | .751983 → .751898 | .495733 → .495223 |
| CA observer | .953000 | .752251 → .752298 | .528763 → .528223 |
| CA depth16 | .547826 | .780701 → .801065 | .563869 → .554827 |
| CV record | .937607 | .619532 → .619949 | .503684 → .500331 |
| CV observer | .947698 | .619966 → .620551 | .518004 → .516040 |
| CV depth16 | .537101 | .730934 → .744706 | .648501 → .656880 |

Across 138 introduced scale-specific groups, all 828 consolidated weight/domain bounds were positive; in native leave-region-out comparisons 461/462 were positive. For equal-depth estimates the bound is computed in each draw before averaging. It is not calculated from averaged marginal overlaps. All 124 full-weight introduced TDWG3 annual changes had absolute value below .01, but only 92/124 under depth16; this is a descriptive magnitude, not an equivalence margin or evidence of independent convergence.

### S4.2 Common environmental availability reference

For D1, b_r denotes the smoothed, area-weighted climate background in each range. On the common density-floor support, b*=min(b_N,b_I) and a_r=b*/b_r. First form P_r^B=a_r(e)P_r/z_r with z_r the retained original probability mass. Compute the new trait marginal using the adjoint of the environmental kernel. Then calculate the new common phenotype mass and apply C to these background-standardized distributions. The common-background and common-phenotype operations are not interchangeable; a ratio evaluated from the raw trait marginal generally would not balance the new trait marginal. The same identity and TV bounds apply to the adjusted distributions. Analogue support, retained mass and effective observation/observer counts are reported separately.

| Species / background | Background-only TV (record / observer) | Background+phenotype TV (record / observer) |
|---|---:|---:|
| CA 200 km | .523422/.518433 | .522793/.518201 |
| CA full WCVP | .527997/.525600 | .527472/.525477 |
| CV 200 km | .323615/.329412 | .324616/.330617 |
| CV full WCVP | .346748/.349244 | .347984/.350684 |

The 200-km background uses contemporary all-wild occurrences and is a retrospective availability approximation. It is not heldout prediction. Original probability retained after both standardizations (record) is CA .355575/.392816 and CV .301859/.564019 (native/introduced). D1 has 1,188 group/background/weight rows: 227 supported, 666 insufficient background points, 276 insufficient observations, 19 insufficient standardized ESS. Only 14 introduced TDWG3 groups meet both background and both weight conditions; eight have limited common support. This does not reduce the scope of unadjusted A–C. Differences in stage-specific TV are not additive or causal attribution fractions. Native observer-half comparisons are repeatability diagnostics, not invasion nulls.

### S4.3 Heldout geographic transfer

D2 fits the fixed conditional presence-background relative intensity objective with normalized record weights w and independent quadrature weights b:

L(beta)=log(sum_j b_j exp(f_j beta))−sum_i w_i f_i beta + .1 ||beta||²/2,

where f consists of the five native-training standardized climate axes and their squares. Three geographical block hash folds crossed with two observer halves define disjoint heldout test sets. Training and recipient calibration exclude both the heldout geographic fold and observer half. For target-group background use the opposite observer half and exclude both focal species. Native training background defines the fixed analogue gate. Test-background normalization is distinct from fitting on test occurrences.

For the marked extension, eight soft anchors are the products of native q25/q75 for three standardized traits. Normalized Gaussian memberships H_k(T) sum to one. Each component's native relative response is fitted using weights w_i H_k(T_i); native component mass pi_N,k defines the mixture. In the recipient-calibrated mixture M_R, the component climate coefficients are unchanged, but mark weights pi_cal,k are estimated from independent recipient calibration observations. Each component is normalized on the calibration background before mixing; the entire predicted intensity is normalized on the heldout background for scoring. A recipient-calibration unmarked model U_I is a separate benchmark, not a native-only forecast. Soft anchors are a fixed approximation for this prediction test, not C's exact continuous marginal standardization.

| Species/background/weight | M_N−U_N | M_R−U_N | U_I−U_N |
|---|---:|---:|---:|
| CA area record | +.004108 | −.000983 | +.472907 |
| CA area observer | −.002358 | −.005742 | +.323730 |
| CA nonfocal record | +.002341 | +.004162 | −.232942 |
| CA nonfocal observer | +.003978 | +.004612 | −.211644 |
| CV area record | +.028116 | +.000039 | +.671124 |
| CV area observer | +.025355 | +.000742 | +.488839 |
| CV nonfocal record | −.000912 | +.007873 | +.231920 |
| CV nonfocal observer | −.005137 | +.001086 | +.121400 |

Gains are paired mean log relative densities on common all-model test records. Area/proxy common support is CA 24,943/24,176 (of 40,577), CV 23,230/18,049 (of 44,077). The two backgrounds are different reference measures and scores across them are not directly comparable. All 48 fold/weight/background conditions and 480 optimization fits completed; the folds share training data. No formal equivalence test, p-value or causal interpretation. A mixture can be more flexible even absent trait-specific biology; small positive gains should not be uniquely attributed to measured traits. All 672 paired gain rows and 560 scores remain in the original artifact.

Controlling sources (each includes design, implementation/run links, full support and numerical gates): [B](https://github.com/zuizui0223/azami/blob/77d99f43814a06bb66bbc1607868893005ddfef7/analysis/v5/PART2_PHENOTYPE_CONDITIONED_CLIMATE_RESULTS_20261210.md), [C](https://github.com/zuizui0223/azami/blob/77d99f43814a06bb66bbc1607868893005ddfef7/analysis/v5/PART2_COMMON_PHENOTYPE_NICHE_RESULTS_20261210.md), [D1](https://github.com/zuizui0223/azami/blob/77d99f43814a06bb66bbc1607868893005ddfef7/analysis/v5/PART2_AVAILABILITY_STANDARDIZED_NICHE_RESULTS_20261210.md), [D2](https://github.com/zuizui0223/azami/blob/77d99f43814a06bb66bbc1607868893005ddfef7/analysis/v5/PART2_SPATIAL_MARKED_SDM_TRANSFER_RESULTS_20261210.md), [global reconciliation](GLOBAL_SPATIOTEMPORAL_EVIDENCE_20261210.md). Original aggregate artifact identifiers, checksums and figure provenance are in [FIGURES_AND_EVIDENCE.md](FIGURES_AND_EVIDENCE.md).

## S5. Spatial, temporal and biological context: retain alternative estimands and negative results

These analyses address composition and geographic organization rather than the composition-accounting estimand of C/D1. Keep the original R3/R4 reporting locks and uncertainty; do not silently replace their questions with the composition-focused PR231 candidate.

- Broad destination frequency contrasts (PR221) use the fixed native q20/q80 classes and disjoint observer halves. In all six multiblock supported species-destination groups, lower chroma and high outline frequencies are lower and middle outline frequency higher in both halves. This is a broad descriptive pattern, not a selection gradient, independent evolution or a proof that all traits shifted. CV Pacific is a one-block exception for the low-chroma direction. Fixed local climate-core contrasts do not reproduce this uniformly. The local CV Stability comparison is −.053298, conditional block interval [−.121704,−.000167], two-way observer/block interval [−.122939,.016342]. The historical paired-cell frequency, local observer-held-out transfer and all multiplicity failures remain separately reported.
- Broad geographic organization and direct raw-coordinate comparisons show lower total dispersion in CA but not CV. Equal-depth direct regional TV contrasts depend on species and weighting; no general geographic homogenization or convergent/parallel evolutionary trajectory established. The atlas/TPD, local neighbourhood, raw pair semivariance and isolation estimands remain distinct.
- Native annual and seasonal donor models, relative-frequency shifts, bee turnover/context and realm comparisons do not provide a consistent transferable mechanism. Preserve support failures and limited/small positive sensitivities; absence of reliable model improvement does not rule out ecological effects of pollinators or climate.
- Recent region/calendar-month/period decomposition uses 100,865 records, 2018–2021 versus 2022–2025 and opposite-observer-half geographic support. Region plus month accounts for 67.92–101.68% of signed between-stratum joint dispersion across eight specifications, with a negative signed period component allowed. All mean period shifts below .06 native SD. This is an observation hierarchy, not a historical trajectory, annual weather or an equivalence result.
- Historical specimens (17,102 records, 10,054 approximate events across eight countries) support only three focused climatic cases with a collecting-reference framework; the known-accuracy Australian sensitivity fails a gate. Contemporary climatological descriptors of documented specimen locations are not historical weather or matched phenotypes. No origin/date/lag mechanism inferred. These cases remain context rather than a gate for global analyses.

Sources: [PR221 exact signed profiles](https://github.com/zuizui0223/azami/blob/e362670598c05c05b385c83d8745d0f7efeb7cda/analysis/v5/PART2_SIGNED_REASSEMBLY_REPEATABILITY_RESULTS_20261210.md); [regional R4 observation PR216](https://github.com/zuizui0223/azami/pull/216); [raw-coordinate and biotic exploratory evidence PR218](https://github.com/zuizui0223/azami/pull/218); [recent temporal results](https://github.com/zuizui0223/azami/blob/55463f8319bd42ab646a9d0b9d004b1fd545d1de/analysis/v5/PART2_RECENT_TEMPORAL_HIERARCHY_RESULTS_20261210.md); [global scale scope correction](https://github.com/zuizui0223/azami/blob/55463f8319bd42ab646a9d0b9d004b1fd545d1de/manuscripts/v5_two_part_20261126/PART2_GLOBAL_SCALE_SCOPE_CORRECTION_20261210_JA.md); [historical climatic comparison PR230](https://github.com/zuizui0223/azami/pull/230); [global reconciliation](GLOBAL_SPATIOTEMPORAL_EVIDENCE_20261210.md). Older exploratory details remain in these immutable source revisions and original PRs; not represented here as newly independent validation.

## S6. Data, code and production boundaries

The source metadata, observations, observer identities, coordinates, image crops and detailed head-level joins are restricted; neither this supplement nor the figure generator distributes them. The primary analyses reuse authenticated private source snapshots and export aggregate tables with support counts and receipts. The [R1 manifest](https://github.com/zuizui0223/azami/blob/1d033be6433087f351a61abba470b4ad5b42d1cb/analysis/v5/r1_adopted_manifest_20261209.json) and [figure/evidence ledger](FIGURES_AND_EVIDENCE.md) identify frozen outputs. Aggregate-only reproduction of the current Figure 4 and Figure 5 is supported by [build_figures.py](build_figures.py), which requires the five verified ZIPs and checks their hashes. Some Action artifacts expire; retaining their archived aggregate outputs and arranging a durable, rights-appropriate deposit remain necessary before submission. Original photo rights and attribution are separate from observation metadata rights. No claim of open access to protected sources, full biological measurement validation, public archive publication or submission readiness.

This working supplement is not journal-formatted. Final reference metadata, figure licensing/attribution, exact source acquisition dates, detector training/provenance and archived head eligibility configuration should be reconciled with the author's original materials. In particular, the measurement archive and source reconstruction establish the analyzed units and recorded values, but the old photo-level script alone does not establish every head-level aggregation step that produced the current observation-level file.
