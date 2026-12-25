# GEB v47 — show the photographed phenotypes, not a text-heavy workflow (2026-12-25)

[Main PDF](Cirsium_GEB_v47_Main.pdf) · [Main Word](Cirsium_GEB_v47_Main.docx) · [Supporting PDF](Cirsium_GEB_v47_Supporting.pdf) · [Supporting Word](Cirsium_GEB_v47_Supporting.docx)

## Figures
- [Fig. 1](Fig1.pdf): actual three archived source photographs, detector boxes, visual enlargements and head-level angle/chroma/outline values; the archived context, tight crop, floral mask and contour of head 1 explain the measurements. Two panels rather than prose boxes. The example values are not claimed to be observation medians or independent detector-validation outcomes.
- [Fig. 2](Fig2.pdf): geographical sampling, native and introduced maps.
- [Fig. 3](Fig3.pdf): R1 intertaxon resemblance.
- [Fig. 4](Fig4.pdf): R2 functional gradients.
- [Fig. 5](Fig5.pdf): R3 climatic novelty versus floral novelty.

## Production pipeline trace
Checked actual implementation rather than inferring an image processing workflow from the manuscript:
1. [Production shard runner](../../../legacy/ch1_global/v2/72_run_exhaustive_continuous_trait_shard.sh) downloads medium iNaturalist photos, uses archived YOLO weights, confidence 0.25, tight-crop padding 0.12 and context padding 1.5, then calls the v2 measurement routine.
2. [v2 continuous measurement](../../../legacy/ch1_global/v2/56_run_primary_traits_continuous_v2.py) computes foreground PCA, directs the principal axis using median floral-pixel projection and compares it with image vertical; applies mutually exclusive floral-pixel masks. [Base routine](../../../legacy/ch1_global/v2/52_measure_primary_traits_continuous.py) computes projected outline geometry, mirrored estimates and trait-specific usability. The recorded angle is not a stem-bend angle or gravity-calibrated measurement.
3. [Production merge](../../../legacy/ch1_global/v2/73_merge_exhaustive_continuous_shards.py) groups the usable head records by observation ID and takes trait-specific medians across heads directly, not the median of photo medians. Separate photo summaries support technical checks.
4. [Audit receipt](../audit13.json) documents 100 shards, 777,766 queued photos, 637,745 detector-positive photos, 1,255,791 head detections and 406,582 detector-positive observations; usable heads: angle 863,191, chroma 1,053,623, outline 952,578. All 406,582 observation summaries were checked with zero count/median mismatches per trait.
5. [Archived overlay builder](../../../legacy/ch1_global/v2/78_build_figure1_measurement_audit.py) calls the production measurement functions for overlays; [source composite and measurements](../../../legacy/v3/reproducibility/figures/source/Figure_1_real_photo_measurement_provenance.csv) and [photo credit manifest](../../v4_s1_s2_frozen_20261025/FIGURE1_PHOTO_CREDITS_20261030.json) identify real historical examples and recorded licenses. Source composite SHA256 verified; nine displayed values checked against original CSV before rounding. We did not draw an artificial measured axis or use the outdated 1.1° raster orientation label. Insets 2–3 are visual crops inside the recorded box, not recreated production crops.

## Checks and rebuild
Based on [v46](../GEB_v46/README.md), commit 24df453395f5b55eb6f19b077239a8d3efe2ea0a. Only Fig. 1, its caption and two obsolete Fig. 1c references changed. Main PDF 16 pages; checked page 12 with Fig. 1 and caption intact. Fig. 2–5 embedded image bytes and standalone files unchanged; SI DOCX/PDF byte-identical. No estimates rerun; no submission or data release.

`python build_fig1.py ../../../legacy/v3/reproducibility/figures/source/Figure_1_real_photo_measurement_provenance.png measurements.csv Fig1.pdf`
`python revise_v47.py ../GEB_v46/Cirsium_GEB_v46_Main.docx Fig1.png Cirsium_GEB_v47_Main.docx`

The older archived composite is the high-resolution layout source, but original individual photographs, particularly head 1, are intrinsically low resolution; no generative enhancement was used.
