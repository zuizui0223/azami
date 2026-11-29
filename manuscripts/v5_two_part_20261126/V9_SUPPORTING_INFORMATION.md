# Supporting information for Climatic resemblance and the redistribution of floral variation in native and introduced thistles

This supplement identifies the observations behind each comparison, the denominators used for the three measures in Figure 4, and the tests behind both curves in Figure 5. The [supporting tables](Azami_supporting_tables.xlsx) contain the archived numerical estimates and sensitivity results. Tables A1–A3 below give counts and definitions for reading those files. Figures S1–S4 retain the journal figure numbering.

## A1. Sampling and measurement units

**Table A1. Native records available for the balanced comparisons.** The shared source contained 157,822 quality-screened photographic records from 242 taxon names. Each grain applied its own eligibility criteria of at least 40 records and eight occupied cells per taxon. The 24 draws selected eight cells per eligible taxon. A taxon–cell unit is one taxon in one geographic grid cell. Counts across grains overlap.

| Geographic grain | Eligible taxa | Records in eligible taxa | Taxon–cell units | Taxon–cell units per draw |
|---|---:|---:|---:|---:|
| 1° | 63 | 153,843 | 7,117 | 504 |
| 5° | 31 | 132,998 | 814 | 248 |

In the focal-species comparison, 297,622 wild records preceded observer–cell deduplication. The climate cohort retained 144,178 records before restriction to three usable traits. Complete records numbered 18,505 native and 22,269 introduced for *Cirsium arvense*, and 13,115 native and 25,532 introduced for *C. vulgare*. Complete-record 1° cells numbered 1,366 and 860, and 1,113 and 1,139, respectively. Coverage determined focal-species eligibility. The two-species cohort overlaps the native source above. [Taxon selection and source design](PART2_DESIGN_AND_CASE_SELECTION.md)

## A2. What the photographic checks establish

After the detector localized a candidate capitulum, the pipeline calculated a median chroma over selected pixels. The routine centered the OpenCV a and b channels on zero before calculating CIELAB chroma. A dominant red–magenta class supplied the selected mask when present. Otherwise the routine combined the floral masks. The record-level measurement summarizes eligible heads within an observation–photo record. One photograph may contribute different sets of heads to the three trait medians. [Measurement definitions and original implementation](../v4_s1_s2_frozen_20261025/SI_PHOTOGRAPHIC_TRAIT_MEASUREMENT_DEFINITIONS_20261029.md)

**Repeatability.** A historical mirror check included 6,626 heads. The usable fractions were 87.2% for colour, 80.4% for outline and 69.2% for orientation. After quality control, the 95th percentile of the original-versus-mirrored orientation discrepancy was 4.67°. In a different technical exercise on 100 heads from 100 source-assigned taxa, shifting the detection box by 5% gave an orientation rank correlation of 0.758 and a 95th-percentile discrepancy of 54.1°. These two exercises indicate which image transformations can affect the measurements. They used different samples from the matched comparisons and lacked a field or hand-labelled reference. [Technical-audit summary](../../analysis/ch1/image_to_trait_automated_technical_audit_summary.json)

**Which pixels were measured.** An earlier visual review selected 36 *C. vulgare* candidate heads for illustrations. Applying the original routine reproduced their recorded chroma values within rounding. Inspection of the masks nevertheless found non-corolla pixels, including background or involucre in photo 212773330 (C* = 24.3311) and non-corolla pixels in photo 459107077 (C* = 50.1199). Reproducing the numerical value can therefore reproduce a segmentation error. The review changed which photos illustrated the poster. The matched-model results still use the archived measurements. The inspection has no sampling weights or random denominator for estimating a population error rate. The direction and size of any resulting bias in curvature remain unknown. The source is the first-slide speaker notes in the final poster, in the section dated 20 November 2026. [Lower-chroma example](https://www.inaturalist.org/photos/212773330) · [Higher-chroma example](https://www.inaturalist.org/photos/459107077)

**Availability.** In a separate introduced-range audit of *C. vulgare*, the equal-cell-weighted fractions with usable chroma were 0.62449 inside and 0.63424 outside the native 95% climate core (959 and 190 cells in the shared environmental background). All 12 within-region availability trend tests had Holm-adjusted P = 1. This checks coverage among submitted records. It cannot quantify which plants went unphotographed, which masks contained non-floral pixels, or how much lighting altered their recorded values. [Observation audit and inference families](../../analysis/v5/results/phenotype_observation_audit/RESULTS_JA.md)

A validation directed at Figure 5 would sample from its actual contributing records, retain cell and matched-pair identifiers, and stratify by comparison group and native-reference chroma quantile so both tails are represented. Reviewers blinded to group and model results could label usable corolla pixels and recompute chroma on the same original images. With the original inclusion probabilities retained, changes in chroma could be summarized by group and chroma stratum. A refit of the same matched model after a defined mask correction would test sensitivity of the curvature itself. This validation has yet to be done.

## A3. Three denominators for climatic and trait novelty

**Table A2. Primary estimates and their units.** Each species has its own native reference. The first row measures occupancy mass, the next two describe the geometry of smoothed trait sets, and the last two use calibrated distances. The point clouds in Figures 4, S2 and S3 sample estimated sets. Individual points in those panels are simulated by the hypervolume algorithm from the empirical inputs. The Figure 5 models use their own matched cells and do not condition on membership in the estimated hypervolume intersection.

| Quantity | C. arvense | C. vulgare | Denominator or reference |
|---|---:|---:|---|
| Introduced climatic occupancy outside the native 95% core | 18.8% | 44.0% | Total introduced background-corrected density in two climate PC axes |
| Fraction of novel-climate trait volume shared with native cells | 98.3% | 81.5% | Three-dimensional novel-climate trait volume, 30 or 190 novel cells |
| Shared fraction in eight equal-cell-number draws | 72.3–88.2% | 63.5–75.7% | Same volume ratio after balancing cell counts, min–max across draws |
| Trait-familiar among climate-novel introduced cell–draws | 96.2% | 92.4% | 3,593/3,734 and 10,506/11,373 cell–draw classifications over 32 reference draws |
| Region-centred climate–trait rank correlation | 0.063 | 0.150 | Introduced cells with block support, 857 in 15 regions and 1,126 in 24 |

In the full trait fits, reference native cells numbered 1,366 and 1,113. Intersection divided by union (Jaccard) was 0.327 and 0.609. A small comparison volume can lie nearly inside a larger native volume and still have a low Jaccard value. Variation across equal-cell-number draws shows sensitivity to native reference coverage. These draws provide neither a confidence interval nor matched native and introduced geographies. The five-dimensional raw introduced/native climate volume ratios of 0.912 and 2.158 use another denominator. [Gaussian hypervolume outputs](../../analysis/v5/results/PART2_R_HYPERVOLUME_RESULTS_20261128.md) · [Calibrated novelty and regional tests](../../analysis/v5/results/PART2_HYPERVOLUME_RESULTS_20261128.md)

## A4. Two matched contrasts in photographed chroma

**Table A3. Design and results behind Figure 5 for C. vulgare.** Each geographical cell has equal total weight within the fit. Each matched pair contributes a profiled intercept. Other traits are held at their reference values for the plotted chroma curve.

| Design feature | Figure 5a | Figure 5b |
|---|---|---|
| Ratio orientation | Introduced / native | Novel / analogous within introduced range |
| Basis of matching | Five annual climate variables | Geographic distance within 20° blocks |
| Matched pairs | 338 | 146 |
| Photographic records in fit | 2,645 native, 7,180 introduced | 2,188 analogous, 2,071 novel |
| Regional replication | 13 native and 20 introduced blocks | 14 introduced blocks |
| Curvature coefficient (pointwise 95% interval) | +0.1417 (0.0818 to 0.2015) | −0.1655 (−0.2904 to −0.0406) |
| Holm-adjusted P for curvature | 0.002844 across 12 coefficients | 0.026367 across 24 coefficients |
| Inference | Sandwich variance allowing pairs with shared block endpoints to covary, t reference with 12 df | Within-region efficient-score sign reversals for P values, region-clustered pointwise intervals |

The fitted relative ratio is exp(bz + cz²), with z centered at the native chroma median and scaled by its native SD. In Figure 5b the median is C* = 29.2746 and the ratio there is 1 by definition. The continuous fitted peak is at C* = 48.9675 with a ratio of 1.36973. The nearest archived plotting-grid maximum is at 49.0656. Both positions round to approximately 49 C* units. Neither position has a separate inferential test. The 101 archived points for each main curve agree with the fitted formula to floating-point precision.

The first-order term in Figure 5b has an estimate of +0.4564, raw P = 0.00513 and Holm-adjusted P = 0.11279. Under the alternative density-surplus definition the quadratic term is +0.0393, Holm-adjusted P = 1, using 316 pairs. The earlier rank-based result and the later continuous fit used the same underlying records. These two representations do not supply independent replication. The observed positive curvature in 5a and negative curvature in 5b describe separate comparisons. No formal curvature-difference test was performed. Figure S1 includes results for both species and both novelty definitions. [Matched-range specification](../../analysis/v5/PART2_MAINTENANCE_REDISTRIBUTION_CONTRACT.md) · [Within-introduced estimates and sensitivity](../../analysis/v5/results/phenotype_continuous_enrichment/RESULTS_JA.md)

## A5. Figure provenance and additional analyses

Figures 2 and 3 reuse archived permutation summaries and pointwise taxon-bootstrap intervals. Figure 2c shows the genuine profiles of two selected taxon–cells and has no independent inferential weight. Figure 3 includes all five climatic coefficients for all three traits at each grain. The two spatial grains reuse records. The archived complete set of 30 pointwise intervals should accompany any discussion of the two water-related associations. [Native-range results](../../analysis/v5/results/native_seasonality/RESULTS_JA.md)

For Figure 1c–e, the image panels were traced to the annotated measurement plate for *C. pannonicum*, iNaturalist observation 295734197, photo 532420148, © Bobo-X, CC BY 4.0. Detection, geometry and mask overlays, image cropping and journal lettering are derivatives. The journal panel rasters correspond to the historical source plate and the displayed values (0.7°, 1.59 and 33.3) agree with the archived head measurements after rounding. This is an illustrative head. [Historical plate](../../legacy/v3/reproducibility/figures/Figure_1_v2_measurement_pipeline.pdf) · [Credit and licence record](../v4_s1_s2_frozen_20261025/FIGURE1_PHOTO_CREDITS_20261030.json) · [Original photograph](https://www.inaturalist.org/photos/532420148) · [Licence](https://creativecommons.org/licenses/by/4.0/)

The raster cell boundaries of the two Figure 1 maps are consistent with a 5° geographic display grid. The original renderer and any minimum count for showing a cell have not been verified for these exact maps. The two densities are descriptive displays. The 1° and 5° analytical sampling units are defined in Table A1.

Figure S4 uses selected photographs from the constituent cells of actual plotted comparisons. The overlay, the cell median and the partial-regression coordinate refer to different levels of aggregation. The archived credit lines identify *C. hookerianum*, © Étienne Léveillé-Bourret (photo 424471454), *C. erisithales*, © Matteo Martini (423742368), *C. ciliatum*, © Алена Ручка (425613808), and *C. oligophyllum*, © Alexander Wentworth (327626455). All four were recorded as CC BY. The specific licence version for each S4 image still requires confirmation before submission.

Regional cancellation and variance decomposition are archived supporting analyses. The journal Figure S1 shows the all-species chroma contrasts. The broader evidence ledger preserves the full coefficient families, sensitivity to sampling and data support, direct species comparisons, and the unsuccessful reconstruction of the chroma curves from environmental predictors. The absence of independent support for those mechanisms limits the interpretation of the fitted observational associations. [Spatial decomposition](../../analysis/v5/results/phenotype_curve_mechanism/RESULTS_JA.md) · [Dispersion](../../analysis/v5/results/phenotype_three_axis_dispersion/RESULTS_JA.md) · [Earlier evidence ledger](V5_SUPPORTING_INFORMATION_MAP.md)

The journal figure archive has SHA-256 `d847e8d595e850ef15bae6afc39ea2fe0a88a3c94f844b6464a40f594ff6e3c5`. Its 90 manifest entries matched the archived file contents. The original CSVs and scripts are the numerical source for figure reproduction. The workbook is a derivative of these archived outputs. This verification did not regenerate the original image measurements or refit the statistical models.
