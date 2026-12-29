# GEB v42 — author-approved outline geometry revision (2026-12-29)

**Status: final working manuscript, figures and corrected-cohort main analyses verified.** Not submitted or published. Historical v41 and earlier results remain archived. Integration is tracked in [PR #358](https://github.com/zuizui0223/azami/pull/358).

## Package

- [Main PDF](Cirsium_GEB_v42_Main.pdf) · [Main Word](Cirsium_GEB_v42_Main.docx)
- [Supporting PDF](Cirsium_GEB_v42_Supporting.pdf) · [Supporting Word](Cirsium_GEB_v42_Supporting.docx)
- [Fig. 1](Fig1.pdf) · [Fig. 2](Fig2.pdf) · [Fig. 3](Fig3.pdf) · [Fig. 4](Fig4.pdf)
- [Aggregate numerical results](aggregate/) · [File SHA-256 manifest](SHA256SUMS)

## Method and result lock

- Retain legacy foreground-mask extraction with direct PCA-axis extents: leading-axis span plus one divided by perpendicular span plus one. No rotation/resampling of masks. Use original-view archived detection boxes and original crop reconstruction; no GrabCut. Historical angle and corolla chroma measurements and eligibility rules are unchanged. Finite corrected head ratios are aggregated by observation median; the original-view replay is not a bit-identical implementation of the historical reflection-based outline-quality gate.
- Fixed historical complete-case cohorts only; exclude records without valid corrected outline from both matched arms; no newly eligible records. R1: 157,493/157,822 observations, 241 taxa, 28,920 pairs. R2: 63 taxa, 7,112 cells, 153,527 observations. R3: 45,800/40,479 native/introduced CA and 30,494/43,989 CV observations. Retain prior climate, estimator, bandwidth, scale and 24 draws. The adopted geometry is justified by the independent technical benchmark (median geometric error 24.1% to 13.9%), not by ecological P values.
- R1: +4.7618 pp [2.7729, 6.7507] for affinity 0–0.9 after count, geography and section adjustment, spatial/taxon covariance and 152 successful covariance-refitted deletion blocks. Cross-continental: 13,534 pairs; standardized β 0.03478 [0.01348, 0.05608]. Corrected within-taxon three-trait variance fraction: 63.0%, not the historical 70.5%.
- R2: rainfall–angle β +0.11625 (pointwise P=0.04233), radiation–angle β −0.18392 (P=0.01860), precipitation seasonality–chroma β +0.20128 (P=0.000745). All three conditional pointwise 95% intervals exclude zero; only chroma passes Holm15. Pooled associations vary by species, are exploratory, and preserve the original 24-draw schedule, Matérn spatial and section/taxon covariance. No claim of robustness to every resampling scheme or of complete molecular-phylogeny correction.
- R3: floral overlap 0.95620/0.93834 vs five-axis annual climatic overlap 0.08478/0.11041; floral overlaps within native geographical holdout ranges. Historical exterior-volume lattice did not reproduce its original receipt: that endpoint, historical seasonal/region comparisons and other unreplayed sensitivities are not carried forward as current corrected estimates. The primary whole-range result is verified. Do not infer strong uniform plasticity, causal adaptation or genetic change from distributional overlap alone.
- Figure 1 separates unchanged image angle and chroma from the corrected outline geometry with real archived example imagery and direct L/W spans; maps reflect updated matched-cohort counts. Figures 2–4 rebuilt from verified aggregate data. Main and SI PDF layout visually checked (13 and 5 pages). Word files correspond to the same verified assembly. No private observations, keys or raw restricted inputs are exported.

## Provenance

- [Full outline replay](https://github.com/zuizui0223/azami/actions/runs/51772169116), encrypted artifact 17863470412; [measurement comparison](https://github.com/zuizui0223/azami/tree/analysis/measurement-method-review-20261229).
- [Paired R1/R2](https://github.com/zuizui0223/azami/actions/runs/51871158650), [paired R3](https://github.com/zuizui0223/azami/actions/runs/51873395188), [1-degree intervals](https://github.com/zuizui0223/azami/actions/runs/52435296053).
- [Final R1/R2 replay](https://github.com/zuizui0223/azami/actions/runs/52437120076), [final R3 replay](https://github.com/zuizui0223/azami/actions/runs/52437120025), [verified manuscript assembly](https://github.com/zuizui0223/azami/actions/runs/52438754297), artifact 18110905722 (ZIP SHA-256 f400969b8ecab63d7e51a046b75307bfff8de3b5e3a621d4d1f78d5f1b91a937).
