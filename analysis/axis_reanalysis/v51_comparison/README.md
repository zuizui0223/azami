# Within-taxon R2 comparison on the locked v51 panel

[Run 52452835954](https://github.com/zuizui0223/azami/actions/runs/52452835954) at 474189dd572fbb860855931e3780216e37f72822 uses the v51 baseline 86e458138212f42a74f5492310cf2ae443039b79 and historical engine d485c24ce0ed63835d46ffd0b7ea735dfc88a6d0. The [driver](../v51_within.py) restores archived angle and chroma and the direct-axis legacy outline. No GrabCut values enter this analysis. The same 153,527 observations from 63 taxa yield 7,112 one-degree cells. All fits use equal-taxon cell standardization for comparability.

![R2 estimates](comparison.svg)

- v51 reproduces all 15 historical coefficients, intervals and probabilities. The pair projection uses 24 draws and 56 contributing taxa.
- keyed3000 retains the analogue gate and projection but uses three pooled schedules of 1,000 cell-keyed draws, representing 61 taxa. Both the schedule and draw count change. The intervals condition on the projection.
- all_cells is the primary alternative. It estimates within-species fixed slopes using all 7,112 cell medians while controlling for taxon climate means, taxon and section intercepts and slopes and taxon-specific spatial fields.
- coordinates fits the same within-species model at observation locations with six Vecchia predecessors and a 0.1 km lower range bound versus 15 and 5 km for cells. Dense sampling may change leverage. Both alternatives omit the pair filter and use 63 taxa. Their estimand differs from the climate-qualified pair projection.

The alternatives report block sandwich t intervals (19 blocks, 18 df), with model-based sensitivities in model_p. There are 53 taxa mapped to sections and 10 unmapped taxa processed separately. Small block count can limit inference. The historical projection uses conditional model-based normal intervals. All fits converged from both starts. One covariance parameter reached a bound for cell chroma and outline and coordinate angle. Holm corrections cover 15 slopes within each method. These are exploratory analyses on reused data.

The two angle slopes retain direction but shrink under both alternatives. Precipitation seasonality and chroma retain nominal support in all four specifications. The coordinate association does not pass Holm15 or the model-based sensitivity at 0.05. The pair gate, weighting and estimator change together when moving to all cells, so individual causes are not isolated. No manuscript changes.
