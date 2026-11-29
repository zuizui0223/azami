# Figure 1 geographic coverage

## Caption

**Figure 1. Global photographic sampling and capitulum measurements.** (a) The native-range comparison comprised 153,843 quality-screened records from 63 taxa in 7,117 taxon-by-cell combinations at the 1° analytical grain. The map shows 153,738 records in 237 occupied 5° display cells. (b) The two focal species contributed 144,178 wild records across their native and introduced ranges after observer–cell deduplication and before trait-completeness filtering. The map shows 144,002 records in 267 display cells. Colours denote pooled records per 5° latitude–longitude cell, with a common count scale. Cells containing fewer than five records are omitted in both panels. The cohorts overlap. (c–e) A photographed capitulum illustrates detector output, two-dimensional angle and outline measurement, and floral-pixel extraction. The image-referenced angle is measured from the top of the photograph (0° upwards, 90° horizontal, 180° downwards). The outlined mask in (e) supplies the photographic CIELAB chroma measurement. The archived illustration shows *Cirsium pannonicum*, photo 532420148, © Bobo-X, CC BY 4.0, cropped and annotated. Coastlines from Natural Earth, 1:110 million.

## Counts and reconstruction

| | Native comparison (a) | Focal species (b) |
|---|---:|---:|
| Eligible records | 153,843 | 144,178 |
| Occupied 5° cells | 295 | 351 |
| Displayed cells with ≥5 records | 237 | 267 |
| Displayed records | 153,738 | 144,002 |
| Records in suppressed cells | 105 | 176 |

The native data reconstruction used the frozen photographic source, the 350-name WCVP authority extract, the original observation-level measurements and three source-verified CHELSA rasters. The WCVP native population contained 313,350 observations. Complete eligible photographic angle, chroma and outline values and finite three-axis climatic data retained 157,822 native observations across 242 taxa. The original coverage rule of at least 40 observations and eight occupied 1° cells retained 63 taxa. All 237 displayed native cell locations and counts matched the frozen `h3c_primary` geographic coverage archive individually. The focal cohort was obtained by the original observer–cell deduplication, prior to phenotype eligibility filtering. A coverage map represents photographic sampling density.

The export pools taxa and ranges within each map. It contains panel, 0-based 5° latitude bin, 0-based 5° longitude bin and count, with inclusive lower edges −90° and −180°, respectively. The count threshold applies after pooling. Only displayed bins appear in the CSV. Neither measurement outcome nor contributor-level attributes are present.

## Rendering

The published aggregate CSV suffices to reproduce the new vector maps after acquiring the original Figure 1 PDF, the renderer and the Natural Earth land file. The renderer verifies the land file SHA-256 and both map totals. It retains the existing photographic panels from the archived PDF and verifies pixel-equivalence of the entire measurement region at twice the native PDF point resolution.

```bash
curl -L https://raw.githubusercontent.com/nvkelso/natural-earth-vector/master/geojson/ne_110m_land.geojson -o ne_110m_land.geojson
python render_figure1.py --cells figure1_cells_5deg.csv --land ne_110m_land.geojson --plate original/Figure_1_sampling_and_measurements.pdf --output rebuilt/Figure_1_sampling_and_measurements.pdf
```

For independent private-source regeneration use `figure1_map_counts.py --help` from an environment with the original azami analysis package (reference commit `4f8c898a83b2166cef36b3fd310c1c62f2b88047`). The `--reference-coverage` argument accepts the frozen file `analysis/v4/results/20261030_SAMPLING_COVERAGE_SOURCE_VERIFIED.json`. Inputs include the five-axis, observer-balanced focal cohort and the original CHELSA BIO12, BIO01 and RSDS mean TIFFs in the filenames described by the script.

[Source coverage code](https://github.com/zuizui0223/azami/blob/4f8c898a83b2166cef36b3fd310c1c62f2b88047/analysis/v4/submission_sampling_coverage.py) · [Photograph](https://www.inaturalist.org/photos/532420148) · [Photograph licence](https://creativecommons.org/licenses/by/4.0/) · [Natural Earth land](https://www.naturalearthdata.com/downloads/110m-physical-vectors/110m-land/)
