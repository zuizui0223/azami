# v12 | Photographic measurements and references

Based on the merged v11. The results and R2 discussion are unchanged. No refit, new photographs or private records are included.

## Reading the archived workflow

- [07_screen_downloaded_images_with_yolo.py](https://github.com/zuizui0223/azami/blob/5057cb230e947c028028df006061c314b351cc6d/legacy/ch1_global/v2/07_screen_downloaded_images_with_yolo.py) — Candidate regions. Detector weights are supplied at runtime.
- [52_measure_primary_traits_continuous.py](https://github.com/zuizui0223/azami/blob/5057cb230e947c028028df006061c314b351cc6d/legacy/ch1_global/v2/52_measure_primary_traits_continuous.py) — Foreground, outline rotation, reflection and quality checks. Do not use the original stem-axis function for the v2 angle.
- [56_run_primary_traits_continuous_v2.py](https://github.com/zuizui0223/azami/blob/5057cb230e947c028028df006061c314b351cc6d/legacy/ch1_global/v2/56_run_primary_traits_continuous_v2.py) — Overrides both angle and colour routines. The reference vector is (0, −1). Red–magenta dominance changes which mask contributes chroma.
- [53_aggregate_primary_trait_continuous.py](https://github.com/zuizui0223/azami/blob/5057cb230e947c028028df006061c314b351cc6d/legacy/ch1_global/v2/53_aggregate_primary_trait_continuous.py) — Within-photo grouping and separate medians of heads passing each domain flag.
- [v143_part1_restore_native.py](https://github.com/zuizui0223/azami/blob/5057cb230e947c028028df006061c314b351cc6d/analysis/v5/v143_part1_restore_native.py) — Native recovery reads unique observation IDs, usable counts and archived medians. Counts alone do not establish bitwise recovery.
- [phenotype_three_axis.py](https://github.com/zuizui0223/azami/blob/5057cb230e947c028028df006061c314b351cc6d/analysis/v5/phenotype_three_axis.py) — Observation-level eligibility and raw field mapping.
- [native_introduced_opportunity.py](https://github.com/zuizui0223/azami/blob/5057cb230e947c028028df006061c314b351cc6d/analysis/v4/native_introduced_opportunity.py) — iNaturalist snapshot and June WCVP/TDWG3 authority.
- [recover_focal_pairs.py](https://github.com/zuizui0223/azami/blob/5057cb230e947c028028df006061c314b351cc6d/manuscripts/v5_two_part_20261126/v10_validation/recover_focal_pairs.py) — Selected focal chroma check pools usable heads by observation. This code does not establish the pooling rule for every endpoint.
- [SI_PHOTOGRAPHIC_TRAIT_MEASUREMENT_DEFINITIONS_20261029.md](https://github.com/zuizui0223/azami/blob/5057cb230e947c028028df006061c314b351cc6d/manuscripts/v4_s1_s2_frozen_20261025/SI_PHOTOGRAPHIC_TRAIT_MEASUREMENT_DEFINITIONS_20261029.md) — Historical measurement definitions. The v4 cohorts differ from the current analytical samples.

## Before submission

Recover the detector checkpoint, invocation settings and observation archive builder, including multiple-photo pooling for angle and outline. Confirm data accessions. The bibliography uses short author labels and stable identifiers. The 1974 Mogford papers have separate labels. Expand author lists once the journal format is selected. The WorldClim citation describes the secondary data family. Confirm the precise release of that diagnostic.

## Rebuild

Run `python v12.py` beside the v11 Word document and references12.psv. Convert with LibreOffice using `soffice --headless --convert-to pdf Cirsium_integrated_v12.docx` and run `python check12.py` with python-docx and PyMuPDF. The check compares the citation targets embedded in both files and preserves the 32-page review layout. It does not test URL availability.

