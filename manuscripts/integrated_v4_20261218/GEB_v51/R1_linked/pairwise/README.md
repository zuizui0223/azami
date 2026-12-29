# Figure 3 | Pairwise R1 analysis

[Proof with caption](F3_pairwise_proof.pdf) · [Vector PDF](Fig3.pdf) · [PNG](Fig3.png) · [Verification](checks.json)

## Suggested manuscript wording

### Methods

Each native observation contributed one point in a three-dimensional space defined by head angle, floral chroma and outline ratio. Each coordinate was the median for that trait across eligible heads in the observation. We standardized each axis using a common mean and standard deviation with equal weight per taxon. Within each taxon, we gave each observation equal weight and estimated its taxon's joint distribution using a Gaussian kernel (bandwidth 0.5 SD, grid spacing 0.25 SD).

For each pair of taxa we summed the smaller of their two probability masses at every grid point. This floral overlap ranges from zero for disjoint distributions to one for identical distributions. For example, if a combination of angle, chroma and outline accounts for 2% of observations in one taxon and 5% in the other, it contributes two percentage points to their overlap. We measured climatic affinity separately as the normalized inner product of the two five-variable climate densities.

We regressed standardized floral overlap on standardized climatic affinity across 28,920 pairs, adjusting for sample sizes, geographic distance and taxonomic section. The covariance model accommodated repeated taxa, section membership and spatial structure. We expressed the adjusted change in floral overlap for an increase in affinity from 0 to 0.9 in percentage points and obtained a 95% interval from 152 block deletions with covariance refitting. We repeated the analysis for North America–Old World pairs, omitting the constant same-section term.

### Results

Across 241 native taxa, pairs shared an average of 39.0% of their flower-head distributions. Predicted overlap increased by 4.8 percentage points as climatic affinity rose from 0 to 0.9 at fixed covariates (95% deletion interval 2.8–6.8). Individual pairs varied widely. For example, *C. nivale* and *C. arvense* shared 73.3% of their floral distributions despite a climatic affinity of only 0.003. The positive association persisted among 13,534 pairs spanning North America and the Old World (standardized β = 0.0348, 95% deletion interval 0.0135–0.0561).

### Discussion

Taxa occupying similar climates tended to share a larger fraction of their flower-head phenotypes, even across continents. A taxon can share common combinations of orientation, colour and outline with another while retaining distinctive forms elsewhere in its range. This pattern is consistent with climatic convergence. Shared ancestry and the sorting of pre-existing forms among climates could also generate it. Distinguishing these histories requires evidence of how the traits changed along independent lineages.

## What the original analysis actually used

- [Successful production job](https://github.com/zuizui0223/azami/actions/runs/52437120076/job/162210852935). The executed [adopt_r1.py](https://github.com/zuizui0223/azami/blob/ef3dbc078d666685aeb68f852cbce6cc2fcb295b/analysis/axis_reanalysis/adopt_r1.py) and [adopt_cross.py](https://github.com/zuizui0223/azami/blob/ef3dbc078d666685aeb68f852cbce6cc2fcb295b/analysis/axis_reanalysis/adopt_cross.py) match main at f7bfa0a. The upstream analysis snapshot was [a1272db](https://github.com/zuizui0223/azami/blob/a1272dbebde1335b8b9f268603347fe8e5983d40/analysis/v5/part1_v18_r1_count_audit.py).
- Response before standardization: O(i,j) = Σ min[pᵢ(θ,C*,L/W), pⱼ(θ,C*,L/W)]. Each mass grid sums to one. The fitted response is (O − mean O) / SD O over pairs. The predictor uses a different metric, with the climate density inner product approximated by averaging two Sobol feature Gram matrices before normalization. The regression has no individual photograph as a row.
- The previous three-way density and peak were descriptive graphics. This revision removes both. The minimum is evaluated on each pair's 3D grid before summing over outline for the 2D display. The projected contour intersection is not the response. The three pairs were chosen for illustration and are not an independent test. Each pair's overlap matched exactly one row of the stored pair array within 1e-12. The first two climatic affinities were also checked against the original example receipt.
- The subset is nested and was standardized within that subset. Its affinity range ends at 0.812. No 0.9 extrapolation is shown for that subset. The two coefficients answer whether the association is positive in each comparison. They do not test equality of slopes.
- This is a source and output audit with numerical replay of plotted distributions and summaries. The 152 and 150 covariance refits are the original run's results. No new fit was used to choose the examples or outcome.
- To render, run `python draw_pairwise.py .. .. /path/to/orig rendered` here with the three original public photographs indicated in [the provenance file](../F3_linked.json), named by photo ID with a .jpg extension. SHA-256 checks enforce the original inputs. The older three-way fields in that file are ignored.

## Additional figure comparisons

- [Cross-continental habitat filtering in amphibians, GEB](https://doi.org/10.1111/j.1466-8238.2011.00719.x). Trait–habitat associations and independent origins require different evidence. The continental subset is shown alongside the full analysis.
- [Convergent and divergent leaf trait distributions, GEB](https://doi.org/10.1111/j.1466-8238.2011.00651.x), Fig. 2. Observed versus expected comparisons require an explicit reference. Here the reference is the fitted climatic gradient. No evolutionary null model was fitted.
- [A Global Regionalisation of Tree Functional Capacity, GEB](https://doi.org/10.1111/geb.70083), Fig. 3. Separate the one-to-one comparisons from the overall environmental relationship.
- [Transcontinental succulent biome, GEB](https://doi.org/10.1111/geb.13089), Figs 1–2. Photographic evidence of form and quantitative comparisons serve different purposes.
- [Stayton, Evolution](https://doi.org/10.1111/evo.12729). Testing independent evolution or closure of ancestral distances would require additional historical information.

