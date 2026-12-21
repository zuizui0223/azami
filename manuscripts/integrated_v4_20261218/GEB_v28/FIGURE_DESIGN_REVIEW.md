# Figure design review — GEB v28 (2026-12-22)

## Published precedents reviewed
These are comparisons of published figure captions and available figure descriptions/PDF pages, not a quantitative survey of GEB's entire publication history.

| Published article | Specific visual approach | Application here |
|---|---|---|
| [Broennimann et al. 2012, GEB](https://doi.org/10.1111/j.1466-8238.2011.00698.x), Figs 6–7 | Native/introduced climatic density and shared ordination axes | Compare distributions in climate and floral space; distinguish occupancy from available climates |
| [Blonder et al. 2014, GEB](https://doi.org/10.1111/geb.12146), oak hypervolume example | Pair plots and distinct colours for species and the overlap | Project high-dimensional distributions transparently; distinguish projected density from original data |
| [Assessing vulnerability of plant functional trait strategies to climate change, GEB](https://doi.org/10.1111/geb.13501), Fig 2 | Trait-space probabilities and nested density contours | Use 50/95% marginal HDR contours for candidate floral distribution panels |
| [Boonman et al. 2020, GEB](https://doi.org/10.1111/geb.13086), Fig 4 | Small multiples of partial trait responses to environmental predictors | R2: three climate gradients with a common trait-change scale |
| [Cardador et al. 2020, GEB](https://doi.org/10.1111/geb.13166) | Compare native and alien niche expansion and unfilling; climate versus human dimensions | R3: separate the two directions of floral-space coverage |
| [Atwater et al. 2018, Nature Ecology & Evolution](https://apirs.plants.ifas.ufl.edu/site/assets/files/381163/381163.pdf), Fig 1 | Two coloured niches; available versus occupied climate, overlap and expansion | Distinguish range occupancy from floral persistence; avoid conflating volume and density |
| [Most invasive species largely conserve their climatic niche, PNAS record](https://pmc.ncbi.nlm.nih.gov/articles/PMC7519298/) | Scenarios of niche overlap, similarity and breadth displayed separately | R3–R4: separate overlap, climatic breadth and redistribution |
| [Climate shapes and shifts functional biodiversity in forests worldwide, PNAS](https://pmc.ncbi.nlm.nih.gov/articles/PMC6329988/), Fig 1 | Map, environmental gradients and functional structure | Sequence from geographic scale to ecological gradients |
 
## Decisions
- Fig 1 retains the real photo measurement and mapped sampling; D remains removed. The pipeline and scope are substantive contributions.
- Fig 2 adds R1 full-pair hexbin and binned means using the original 157,822 observations of 242 taxa (29,161 pairs), restored by [Actions 50834352913](https://github.com/zuizui0223/azami/actions/runs/50834352913). Aggregate outputs and three climate-selected contour contrasts: [analysis source commit](https://github.com/zuizui0223/azami/tree/ed291a423bec93e5b1fe04b91a4c22759473abdc/analysis/v5/results/r1_distribution_visualization_20261222). Only one of three climate-selected contrast examples follows the mean relationship; displaying only that example would not represent the data. All examples remain archived. The raw trend is not the adjusted coefficient.
- Fig 3 is the main R2 result, not an exploratory-status label. Lines are conditional effect contrasts derived from original 1-degree coefficients and intervals; no synthetic observations are used, and uncertainty in the slope is not observation-level variance.
- Fig 4 puts both species on aligned axes; three-dimensional comparison is separated from the five-dimensional annual climate sensitivity. Bidirectional coverage occupies a separate panel.
- Fig 5 aligns range-level and matched-flower climate breadth, with a zero reference; frequency redistribution has its own panel.
- A focal-species density-contour replay was initiated separately (branch manuscript/part2-distribution-visualization-20261222); do not use unverified projected distributions until the original cohort and full-space overlap checks have succeeded.
- Main estimates, interpretation and SI unchanged. The five figure references have been renumbered and supporting Word text checked for main figure references (none).
