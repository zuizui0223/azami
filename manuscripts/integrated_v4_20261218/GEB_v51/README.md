# GEB v51 — five-figure manuscript revision (2026-12-29)

*Global photographs reveal variation and resemblance in thistle flower heads across climates*

Working manuscript, not submitted. Textual baseline: [25 December v49](https://github.com/zuizui0223/azami/tree/f6ad2d535e1268fc4f0362d6f0057cc7a837dfd5/manuscripts/integrated_v4_20261218/GEB_v49), restored in [v50](../GEB_v50/). Evidence: [29 December v42](../GEB_v42/aggregate/).

[Main PDF](Cirsium_GEB_v51_Main.pdf) · [Main Word](Cirsium_GEB_v51_Main.docx) · [SI PDF](Cirsium_GEB_v51_Supporting.pdf) · [SI Word](Cirsium_GEB_v51_Supporting.docx)

[Table S1.1 — botanical reference data](Table_S1_1_botanical_reference.csv) accompanies Fig. S1.1. The table is identical to the v41 source. The starred entry for *C. boninense* (two observations) is excluded under the five-observation minimum.

1. [F1 — photographic phenotyping](Fig1.pdf): archived YOLO detection, original measurement crop, signed orientation, chroma selection, direct projection outline; three manually localized heads ordered by angle. [Source photos and boxes](F1_sources.json) were chosen for visible florets, minimal background in the chroma selection and legible axis and outline overlays. The examples illustrate the procedure and do not estimate accuracy. Pale heads can include bracts and background in the colour mask. The full analysis sample is unchanged. 
2. [F2 — analysis coverage](Fig2.pdf): unchanged maps; clarified plotted and analysed sample counts.
3. [F3 — R1](Fig3.pdf): [Three native observations and trait distributions](F3/README.md), the adjusted climatic gradient across 28,920 pairs and the intercontinental comparison. The [partial residual replay](https://github.com/zuizui0223/azami/actions/runs/52533984931) reproduced the adopted slope. Use F3/draw_pairwise.py for this edition. build_r1_pair.py describes the earlier two-taxon figure.
4. [F4 — R2](Fig4.pdf): unchanged 15 coefficients and three focal relationships.
5. [F5 — R3](Fig5.pdf) · [Preview](Fig5.jpg). Native and introduced kernel density estimates are shown jointly and along each projected axis. The upper curves show climate PC2 or chroma and the right curves show PC1 or head angle. Marginal curves integrate the original grid over the other axis without refitting or changing bandwidth. Grey is the pointwise minimum in each displayed space. Percentages refer to five climate variables or three floral traits. Rebuild with `python build_f5.py ../GEB_v42/aggregate .`.

The paper asks how head orientation and chroma vary with rainfall, solar radiation and precipitation seasonality within native taxa (R2). R1 and R3 place the gradients in the historical context of diversification over millions of years and intercontinental introductions over centuries. The spatial comparisons do not estimate evolutionary rates. The SI title follows the manuscript. Its data, methods and sensitivity analyses are unchanged. Superseded or unreplayed exploratory results are accessible in the [technical archive](TECHNICAL_ARCHIVE.md), not represented as current evidence. The [compact regional regression](../../../analysis/README.md) reuses the same draws for inference and figure summaries. The revised Methods and Appendix S3 explain how taxon matching weights local climate gradients. The Discussion links the rainfall and solar gradients in head tilt to exposure at flowering, and the chroma gradient to seasonal water supply during floral development. These are hypotheses for the observed associations. Appendix S3 also reports [cell sampling sensitivity](https://github.com/zuizui0223/azami/tree/47785cc50ec4bb7163dee02683fc246290f6fee0/analysis/axis_reanalysis/seed_audit) across 1,000 alternative seeds without changing the original estimates. [Numerical validation](https://github.com/zuizui0223/azami/actions/runs/52455841669) and [document checks](https://github.com/zuizui0223/azami/actions/runs/52508871782) preserve the original estimates and figures.

- R1 241 taxa / 157,493 observations / 28,920 pairs: adjusted +4.7618 pp [2.7729, 6.7507].
- R2 63 taxa / 7,112 taxon–cells / 153,527 observations: all three focal pointwise 95% intervals exclude zero; only chroma passes Holm15. Same section, taxon and spatial covariance, 24-draw resampling and prior five climate predictors.
- R3 160,762 observations: floral overlap 95.6% / 93.8%, annual climate 8.5% / 11.0%; full and projected density comparisons are distinct.

[File checksums](SHA256SUMS) · [F1 source receipt](F1_receipt.json) · [F3 source receipt](F3_receipt.json) · [F5 source receipt](F5_receipt.json).
