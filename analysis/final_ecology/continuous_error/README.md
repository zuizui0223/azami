# Continuous-space R2 sensitivity

All native observations meeting trait-specific eligibility were used at recorded coordinates. The analysis retains the frozen GrabCut chroma and archived image-axis angle. Outline has no role in the eligibility of these two responses. No 1-degree regional aggregation, cross-sector analogue gate or minimum cell count is imposed. The estimand is a population within-taxon slope, separate from the historical R2 pair contrast. Both population support and modeling change.

Five predictors enter simultaneously as taxon means and within-taxon departures. Scaling gives each taxon the same total weight. The REML model uses taxon and section random intercepts and slopes and within-taxon Matérn spatial covariance with a six-neighbor Vecchia approximation. Primary uncertainty uses a t reference with independent fitted section blocks and separate unmapped taxa. Model-based intervals are also reported. Block independence is an assumption. The range parameter is in km. The original search interval is 5–5000 km.

The unweighted residual component is compared with a working precision model. For n usable measurements, its relative variance is proportional to 1-f+f*g(n), with g(1)=1, g(2)=0.5 and g(n)=min(0.5,pi/(2n)) otherwise. Overall residual scale is refitted. This is a sensitivity analysis for response error. It cannot remove systematic photographic bias. Variation among pictures also contains biology, and uncertainty in f is not propagated.

- Angle uses the archived repeat subset in [nested variance](../../../manuscripts/integrated_v4_20261218/GEB_v34/inputs/nested_variance.csv) and the count of usable heads as an imperfect proxy for independent photo count. f is the within-observation share of within-taxon variation, 0.5881.
- Chroma uses photo medians reconstructed from all 512 authenticated head shards. f pools within-observation and between-observation components with equal taxon weighting in repeated native records. Counts use distinct photos with finite chroma. The outcome remains the frozen observation median over heads.

## Runs and interpretation

[Run 52438770936](https://github.com/zuizui0223/azami/actions/runs/52438770936) supplied both angle estimates and unadjusted chroma. The other job stopped on incomplete artifact retrieval. Following pagination and an observation-index correction, [run 52439363887](https://github.com/zuizui0223/azami/actions/runs/52439363887) supplied adjusted chroma (62,683 repeated observations) and both additional fits lowering the range bound to 0.1 km. All six usable fits converged from both starts. No data from failed jobs entered the results.

Use combine.py on a directory containing the four original-bound continuous.csv files in separate subdirectories. combined.csv holds the 20 aggregate log estimates with Holm corrections for the three focal and ten total slopes separately within each specification. adjust=1 is the precision sensitivity. Zero repeat counters in adjust=0 indicate calibration was off. chroma_short_range.csv stores the two boundary checks separately.

Only radiation versus angle excluded zero among the three focal slopes under block-based inference, before Holm correction. Its adjusted-precision p was 0.01868 (Holm three 0.05605, model-based p 0.12615). Neither rain versus angle nor rainfall seasonality versus chroma excluded zero. With the shorter range allowed the adjusted chroma scale moved from the boundary to 3.94 km and the seasonality p was 0.145. These are exploratory sensitivity results after prior analyses, not independent replication.
