# Four-component chroma variance bridge — 2026-12-13

Actual PR316 artifact16664501118 SHA256 29c366fbeb546fa9d287b875643b1b7303c4179edfb332db7ec0f2cd8af36a8b, both CRCs and source161089/192 cases/480 summaries/receipt digest checked. Reaggregated all960 positive/strict class-support rows directly from original JSON,2882 algebra checks max1.1102230246251565e-16. Four output files byte-identical rerun. No new fit.

CV global pooled four-way 48 specifications per gate: sum each component over specifications divided by summed net variance difference. These additive ratios of sums are not pooled individual observations, population inference, or independent replication:
| Term | Positive support | Strict support |
|---|---:|---:|
| Frequency redistribution, between-class variance |63.0169%|60.3074%|
| Conditional class mean change |23.5028%|25.6205%|
| Conditional within-class variance change |9.7311%|10.3246%|
| Frequency redistribution, within-class variance |3.7492%|3.7474%|

Frequency_between largest48/48 positive and46/48 strict; both observer halves positive48/48 at both gates. Conditional_mean both halves positive44/48 and42/48; conditional_variance46/48 at both gates. CA frequency_between pooled positive48/48 and46/48; conditional_variance negative48/48 at both gates, conditional_mean mixed14/48 and12/48 positive. No normalized shares for CA mixed-sign net contrast. The response-defined native thresholds do not identify genetic morphs, and mean changes within those classes need not be evolutionary shifts. This partition is not additive to the separate geography/environment decomposition.

Existing PR313 temporal transfer verified report (c5d6d733) independently motivates persistence of CV chroma reweighting: coarse adjusted chroma-only Brier improvement16/16, pair vs main KL improvement0/128 across all contexts; fine-PC3 support1.97–4.47% adjusted. This is a separate frequency estimand, not an explanation of continuous variance. PR314 matched specification comparison (aded99ce) indicates angle rather than chroma useful for CA but small gains and different support. No claim of species interaction. PR317 regional class-moment and PR318 geography/environment runs still pending at check; no inferred result or new predictor search.

Companion verified ZIP azami_JTNM_chroma_four_component_20261213.zip SHA256 44205672936c1f8b29e5f96b0f41ac34670c054284bc609c8b26fa7c57a53199, 7 members CRC pass. Script audit.py SHA256 a7b95f6f56044472bdbe08e498247190fe1a7c390185764862a8bf23e8f3a9ea; four_term_summary.csv ad42a7134dcdd47c567a4620154f69fb6d8c47d1257a5faac541ec712ad1c294. Run OPENBLAS_NUM_THREADS=1 python audit.py azami-16664501118.zip new_results. Part I/main/manuscript unchanged.
