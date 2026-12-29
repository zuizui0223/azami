# Trait-specific R2 sensitivity at 1 degree

[Run 52437245006](https://github.com/zuizui0223/azami/actions/runs/52437245006) used commit 61055cf01804049c912474582411d3630c00df5d. The table transcribes all 45 aggregate log rows to eight significant digits. The workflow artifact retains full precision.

This exploratory analysis followed inspection of complete-case results. Orientation uses archived eligibility, chroma and outline use the frozen GrabCut export. Each trait needs valid climate and location and its own measurement. Counts after cell and observation thresholds include all taxa available for covariance fitting. For keyed3000, 65 of 67 orientation, 63 of 66 chroma and 64 of 67 outline taxa contributed to matched pairs over the draws. All 3000 draws qualified for each trait.

- historical24 retains the original sequential draw algorithm. Taxon changes can alter draws.
- keyed3000 pools three schedules with cell priorities fixed across panels. Compare with ../stable_rarefaction_1deg/conditional_intervals.csv (final_full, pooled, 3000).
- equal_all estimates within-taxon slopes using all eligible cells with equal total weight per taxon. It omits analogue matching and answers a broader question.

Conditional spatial model intervals exclude zero only for the positive chroma association with precipitation seasonality in all three schemes. No association passes Holm adjustment across 15 tests within scheme. These are correlated sensitivities. The two orientation associations lack robust support. No explicit replicate-photo error model was fitted. Manuscript and primary analysis unchanged.
