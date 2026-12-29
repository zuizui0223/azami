# Technical record accompanying v51

This editorial revision preserves the locked v42 estimates and the v49 narrative restored in v50. No method, observation eligibility, spatial correction, section adjustment, estimation or significance threshold was altered in this revision.

## Current evidence

- [Locked analytical aggregates](../GEB_v42/aggregate/) and [method/result lock](../GEB_v42/README.md).
- [Previous supporting information](../GEB_v50/Cirsium_GEB_v50_Supporting.pdf) preserves the complete earlier audit and all discarded or superseded endpoints. [v41](../GEB_v41/) retains the historical measurement-based analyses.
- [Measurement comparisons](https://github.com/zuizui0223/azami/tree/analysis/measurement-method-review-20261229): direct principal/perpendicular pixel projection reduced median geometric error from 24.1% to 13.9%; the comparison did not establish an additional benefit of GrabCut. This is the technical justification for the retained mask plus geometry correction, not a selection on P values.
- The adopted outline replay does not repeat the old outline confidence/reflection/dimension gate: it uses original detection boxes, reconstructed original-view crops, a finite ratio and at least 20 foreground pixels. Only historical complete records are eligible. The R1, R2 and R3 matched cohorts and all model adjustments remain exactly those of v42.
- F1 shows the real archived detection and a newly reconstructed crop of the documented medium source (the archived v49 source image is the large variant). The illustration replays the unchanged angle/chroma routines; the archived production values remain 0.7320 degrees and 33.2866 C*. New illustration values do not replace ecological data. The four high-resolution example photos, boxes and source hashes match v48/v49; original-view outline ratios were recalculated. The pale example visibly includes some non-floret pixels in the selected floral mask; the figure shows rather than retouches this limitation. Photo attribution, source hashes and measurements are in F1_receipt.json.

## Retained historical checks, not current endpoints

The purpose of the editorial separation is to keep the paper focused on its three ecological questions, without losing negative, inconclusive or technical evidence. These checks remain available in the v50 SI and historical analysis folders.

| Historical item | Where retained / current interpretation |
|---|---|
| Old outline nested repeatability (52.2% between photographs) and resolution perturbation (rank correlation 0.69 at half resolution) | v50 SI S1; not measurements of direct-projection outline. |
| Alternative mask extraction, crop or colour methods; unreplayed omission of outline, sparse support and 5-degree regional sensitivity | Measurement-review branch and v50 SI S1/S3; not substitutes for the fixed primary estimands. |
| Exterior climate core and floral hypervolume | v50 SI S2, v41. Historical exterior floral-volume estimates were 99.98% / 98.58% introduced exterior volume inside native space and 88.0% / 92.6% native space represented. The corrected outline run did not reproduce the historical exterior lattice receipt, so these are not current estimates. |
| Historical seasonal, equal-dimension regional and climate-holdout analyses | v50 SI S2/v41 archives. These were not reinstated with corrected outline. Current full-range overlap, native geographic holdouts, equal-depth and three-PC comparisons remain in active SI. |
| Pointwise vs multiplicity-adjusted R2 inference | Active SI S3 and locked aggregate coefficient table. Rainfall–angle, radiation–angle and precipitation-seasonality–chroma have pointwise P = .04233, .01860 and .000745; Holm15 P = .5503, .2603 and .01118. All 15 coefficients remain displayed in F4; no outline coefficient excludes zero. Three highlighted associations were selected retrospectively from broader analysis. |

The geographical comparison is not complete phylogenetic correction; the photographic traits are image-referenced proxies. The main paper retains these qualifications and interprets mechanisms and evolutionary timescale as hypotheses rather than causal identification.
