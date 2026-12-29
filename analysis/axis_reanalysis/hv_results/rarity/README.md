# R3 | Paired climatic and floral rarity

[Actions run](https://github.com/zuizui0223/azami/actions/runs/52548248902) · [analysis](../../novelty_r3.py) · [hypervolumes](../volumes/README.md)

In introduced *C. vulgare*, cells with climate combinations rarer in the native range also tended to have rarer combinations of median flower-head traits (within-region rank correlation 0.188, Holm-adjusted P = 0.002, 1,176 cells in 25 regions). The estimate for *C. arvense* was 0.093 (adjusted P = 0.252, 893 cells in 15 regions). The between-species difference was not tested.

| Analysis | C. arvense ρ (adjusted P) | C. vulgare ρ (adjusted P) |
|---|---:|---:|
| Historical cells, 32 reference draws | 0.062 (0.455) | 0.151 (0.010) |
| Main cells, 32 reference draws | 0.093 (0.252) | 0.188 (0.002) |
| Main cells, all native cells | 0.094 (0.241) | 0.179 (0.010) |
| Main records, all native records | −0.010 (0.169) | −0.020 (0.150) |
| Main records, both outside indicators | −0.003 (0.834) | −0.001 (0.834) |

Replayed the archived R3 bridge rank estimand using the original deduplicated historical support, then applied it to the current full matched observations and projected outline. Both sampling and measurement differ across versions. For each 1° cell we took coordinate-wise medians of the five annual climate variables and three traits. The primary historical comparison averages negative log Gaussian KDE scores over 32 geographic draws of 256 native reference cells before ranking. Native standardization and bandwidth 0.5 apply within each draw. Additive constants, including the native log-density threshold, cancel in ranking. The full-reference analysis uses all native cells. One-region omission estimates for the current *C. vulgare* split statistic range from 0.158 to 0.209.

Rank separately across each species' introduced units, centre within 20° blocks and retain blocks with at least three units and variation in both ranks. Two-sided regional sign flips use the observed allocation and 999 random patterns. Holm correction applies across the two species separately for each specification. The split cell result is the direct historical comparison. Other rows are exploratory. In assoc.csv, cells denotes the number of contributing units, including records for the last two specifications.

Record analyses use individual observations and native observation density. The binary analysis ranks two indicators of falling outside native 95% highest-density regions, using continuous Gaussian KDEs and 32,768 native mixture draws per space to determine cutoffs. This is separate from the volume comparison. binary.csv gives unadjusted counts for all introduced records, including regions without within-region variation. Spatial aggregation changes the weights, reference distributions and traits evaluated. A cell median combination can be uncommon without any single observed head falling outside the native region. The analyses do not establish a temporal change or an evolutionary mechanism.
