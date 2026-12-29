# R3 | Floral containment across ranges and rarity within introduced regions

[Adopted Figure 5](density/README.md) · [Volumes](volume_summary.csv) · [Native benchmarks](benchmarks.csv) · [Paired rarity](rarity/README.md)

The [v51 manuscript](../../../manuscripts/integrated_v4_20261218/GEB_v51/README.md) uses the native and introduced cohorts from the corrected v42 replay. R1 and R2 retain their original methods. No image measurements changed.

1. [Range comparison](../hv_r3.py) · [run 52544986744](https://github.com/zuizui0223/azami/actions/runs/52544986744). Use floral3 and climate5 at q = 0.95. Average the three numerical batches for climate5. Containment divides intersection by introduced volume. The floral_exterior rows refer to a separate exploratory subset and do not enter the paper.
2. [Paired rarity](../novelty_r3.py) · [run 52548248902](https://github.com/zuizui0223/azami/actions/runs/52548248902). Use main_split for the 1° analysis. Other geographical and record-level comparisons appear in Appendix S2.
3. [Unbinned rank scores and lattice checks](../f5_data.py) · [run 52554905006](https://github.com/zuizui0223/azami/actions/runs/52554905006). [Marginal KDE grids](figure5/inputs/) come from the original [R3 replay](https://github.com/zuizui0223/azami/actions/runs/52437120025). Run python density/build.py to redraw from aggregates. Private cohort restoration requires repository credentials.
4. The v51 [document script](../../../manuscripts/integrated_v4_20261218/GEB_v51/adopt_r3.py) starts from commit 3d7f3ae27fd5a8e659f7d1d2f40a786816992444. Use the original v51 files as inputs from the repository root. Run the script with edit, render both Word files using LibreOffice, then use verify with the originals in /tmp/base. The adopted F5 PDF and PNG are copied verbatim from the approved density version.
