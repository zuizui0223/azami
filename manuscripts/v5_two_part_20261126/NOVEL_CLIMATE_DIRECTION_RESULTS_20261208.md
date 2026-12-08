# Direction-specific novel climate — verified results (2026-12-08)

Run [47978907460](https://github.com/zuizui0223/azami/actions/runs/47978907460), job 147183143456, head 960f677a4e01360640592950b84e8e5daa6e61f0: all steps succeeded including synthetic checks, authenticated restoration, R4 replay and export. Artifact 16131252366, 7,118 bytes, SHA-256 d22758b96e7dd4102092671eb1ecd0aa35339bc0082a52a9628e322a202fb0dc: downloaded SHA-256 and ZIP CRC verified. Independent aggregate checks: 12 count, 96 profile, 72 tail, 3 test, 2 replay rows; direction counts sum to original totals, non-suppressed profile and tail differences reproduce, and all six CV marginal tail differences reconstruct exactly as pair-weighted sums across all five directions. This is an aggregate check, not an independent refit. Original 30/146 pairs, 9/14 regions, and low-tail frequencies 18.4361 to 11.3461% and 20.2579 to 10.8681% replayed.

## C. vulgare: all five climate directions

| Direction | Novel cells | Matched pairs / blocks | Mean T (deg C) | Rain (mm) | BIO15 | Low chroma analogous / novel (%) | Difference (pp) | Upper chroma difference (pp) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| PC1 negative | 23 | 23/5 | 4.96 | 1016 | 37.73 | 11.04 / 5.11 | -5.94 | -6.70 |
| PC1 positive | 74 | 35/12 | 10.93 | 966 | 59.93 | 22.82 / 10.46 | -12.37 | +9.22 |
| PC2 negative | 67 | 67/5 | 8.29 | 485 | 63.25 | 22.89 / 13.05 | -9.83 | +7.88 |
| PC2 positive | 11 | 7/5 | 8.79 | 1863 | 36.21 | 19.01 / 17.44 | -1.58 | +12.33 |
| Mixed | 15 | 14/7 | 8.28 | 1032 | 49.23 | 17.02 / 7.62 | -9.40 | -18.53 |

Means are averages of the novel endpoint cell medians among original matched pairs, not global means or causal changes. Directions are local nearest-core displacement classes in the original species-specific PC coordinates. These are not signs of the absolute PC scores or paired climate changes.

All five low-tail point contrasts are negative. PC2-negative accounts for -4.513 pp of the pooled -9.390 pp (48.06% of the net pooled difference; 67/146 pairs), PC1-positive -2.964 pp, PC1-negative -0.935 pp, PC2-positive -0.076 pp, mixed -0.901 pp. This decomposition is arithmetic, not a test of differential contribution. Upper-tail shifts differ in direction, so generalized high-chroma enrichment is not established. PC1-negative mean cell-median chroma +4.193 C*, PC1-positive +6.595 C*, PC2-negative +4.254 C*, PC2-positive +7.480 C*, mixed -3.649 C*. Distinct estimands from lower-tail frequencies.

## Frozen inference

- PC1 negative: 23 pairs/5 blocks, below minimum 8 blocks; descriptive difference -5.938 pp, pointwise percentile interval -18.056 to -2.133. Do not call it significant based on the sparse bootstrap.
- PC1 positive: 35 pairs/12 blocks, -12.365 pp; 95% pointwise percentile interval -22.855 to +0.062, exact enumeration under block sign symmetry raw P=.126953125, Holm-3 P=.380859375.
- Direct positive-minus-negative difference: only 4 shared blocks with 12 negative and 18 positive pairs, fails both fixed direct-contrast gates. Unestimated, not zero.
- CA: PC1 negative 9 pairs/5 blocks, -9.120 pp; positive 17/7, -8.728 pp. PC2 positive 3/3, mixed 1/1 below descriptive gates; PC2 negative absent. All CA analyses descriptive per design.

No directional test passes adjusted significance. Directional differences, equivalence, universal response, shared mechanism and selection remain unestablished. No threshold changes or new significance searches. Existing V14.3 main result remains the pooled focal two-species Holm test, with distinct scope and previously reported sensitivity limitations. The supervisor's question is answered descriptively: the observed lower-tail deficit is not confined to a single PC1 direction, and differing new climates do not necessarily exhibit uniform upper-tail or mean changes. Show all directions rather than only the larger PC1 contrast. Poster may add clearly labelled exploratory supplement, preserving frozen primary figures and separate earlier water-context summaries in the follow-up record. No raw record, coordinates or IDs released; no change to main.
