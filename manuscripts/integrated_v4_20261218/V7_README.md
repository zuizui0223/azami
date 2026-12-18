# From radiation to introduction • author review 7

[Cirsium_integrated_v7.pdf](Cirsium_integrated_v7.pdf) · [Cirsium_integrated_v7.docx](Cirsium_integrated_v7.docx)

## Which result answers which question?

* R1 and R2 retain the among-taxon and regional results of the adopted native analyses. Table 2 shows exploratory partial associations. No test passed the historical 30-test Holm adjustment.
* R3 delineates the native and exterior 95% floral regions in R. The reported measure is intersection volume divided by exterior volume. The exterior cohort includes sites peripheral to the native climatic core. [Original R fit](https://github.com/zuizui0223/azami/blob/manuscript/raw-part2-integrated-20261210/analysis/v5/part2_raw_r_hypervolume.R) and local [source text](original.md). The earlier lattice estimates are numerical sensitivity results.
* R4a changes the response to volume in three-dimensional climatic PC space at common continuous floral points. [R workflow](https://github.com/zuizui0223/azami/actions/runs/50217242514) · [R code](https://github.com/zuizui0223/azami/blob/30e60927378b7ae752951d0ad58070ac4efd780c/analysis/v5/r_nodes.R) · [quadrature and weights](https://github.com/zuizui0223/azami/blob/30e60927378b7ae752951d0ad58070ac4efd780c/analysis/v5/r_nodes.py). The fixed analysis base is PR #288. Only aggregate CSV data are published here.
* R4b uses densities, since set intersections cannot recover how often different forms occur. The percentages of absolute density difference within the intersection of the 95% regions use #287. Attribution to colour-class frequency in CV uses #316 and concerns only differences in climate-standardized chroma variance.

## Reading the R summary

The original 161,089 record cohort generates shared floral quadrature points in Python. Each of two replicates proposes 64 points with probability proportional to the minimum of native and introduced floral densities. Each local climate mixture has at least 20 effective observations and 10 effective observers per range. Weighted stratified sampling with multiplicity approximates each mixture by 512 climate kernel centres. For the marginal control there are eight draws of 512 per range. All volume fits in this check use the R package hypervolume. The input observations are continuous. The procedure does not fit a separate niche for each individual.

In [r_hv_summary.csv](r_hv_summary.csv), mean_ratio averages introduced/native ratios over retained points. ratio_of_means instead divides their mean volumes. fraction_above_one uses only retained points and varies with Monte Carlo precision. rep0 and rep1 are numerical checks. gain and loss group points by the sign of the introduced minus native floral density. They are undefined for marginal fits. These outputs have no population-level confidence intervals.

PR #288 integrates all contributing observations on a climate lattice. The R calculation uses centre-level availability weights and matched finite mixtures. The earlier lattice calculation weights the smoothed climate distribution. The two methods can disagree, especially in sparsely observed tails. The fraction of shared floral probability with increasing climatic variance in #253 is separate from the fraction of points with increasing R volume.

## Rebuilding the draft

Run python figures7.py, python v7.py and python check7.py from this directory. Keep the v6 document for comparison. The figures from Part I and the supplemental correlation panel are reused. LibreOffice can export the resulting Word file to PDF. The final page is for the authors. Earlier drafts and historical results remain intact.
