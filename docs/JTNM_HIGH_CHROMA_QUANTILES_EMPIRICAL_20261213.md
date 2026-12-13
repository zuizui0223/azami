# High-chroma conditional quantiles — verified global results, 2026-12-13 JST

PR321 final run49089830127 SUCCESS, executed head a358884916eea7101ae759fb872135562541d63d. Actual16666400553 SHA256 1ece5485124b498491a6e0246f2fd5773c4f0683e2342dd48159cb3f8cc15047, PR32016665031126 SHA256 39c075e72fd2d22a026b584053f3ce1467f73eb90cba0519277979b3e9a8be6e, PR31616664501118 SHA256 29c366fbeb546fa9d287b875643b1b7303c4179edfb332db7ec0f2cd8af36a8b, original16661388440 SHA256 bf8be97e227493040eedbefc13345b5fc5976fd87a2d7c1aa1fa8ff2b6a10346. Eight member CRCs and receipt/source gates passed. Independent nested previous-summary replay352812 checks; total370984 max1.1102230246251565e-15,108924 gate checks. Four outputs byte-identical rerun. All192 cases/480 summaries,960 depth rows,826 descriptive/134 unsupported. Not a raw quantile refit.

Quantiles are common-climate-weighted averages of within-cell empirical high-category quantiles, not pooled quantiles, population maxima or genetic morphs. Fixed moderate gate >=20 high records,10 distinct observers,10 observer ESS in every support arm; deep40/20/20. Both observer halves use exact same support. Pooled four-way moderate CA40/48 and CV48/48 supported, deep CA36/48 CV24/48. On supported moderate cases common masses CA .007456–.459823, CV .003154–.704399; fractions of original mass CA33.51–97.73%, CV2.02–99.27%. Deep CA .025864–.381928, CV .056642–.677849.

| Moderate endpoint | CA median; sign counts | CV median; sign counts |
|---|---|---|
| Q90 delta |-.298509; negative40/40|+.116225; positive46/48|
| Q50 delta |-.001132; positive18/40|+.056580; positive46/48|
| Upper width Q90-Q50 delta |-.287982; negative40/40|+.055185; positive41/48|
| Lower width Q50-Q10 delta |+.007058; positive22/40|+.050388; positive48/48|
| High-class variance delta |-.112645; negative37/40|+.063272; positive46/48|

Moderate CA upper width negative both observer halves36/40; CV upper width positive both6/48, negative both3/48, CV lower width positive both34/48. Deep CA upper width negative27/36 pooled and19/36 both; CV positive18/24 pooled,5/24 both. Deep high-class variance negative21/36 CA (both14/36), positive22/24 CV (both18/24). CA contraction especially localized to upper tail at moderate support; CV broader high-state distribution and lower-half expansion, but a robust specific increase of its extreme upper tail not established. Support and native scales differ; no species interaction inference. New support restriction of PR320 strict support; do not claim earlier variance signs persist at every gate. Shared observations, no biological sampling intervals or causal/genetic interpretation.

Audit script SHA256 b763d3f50e662a6b9d2d961161d9253e184f6a35946eabe2e081a92be2289bdd. Companion local ZIP azami_JTNM_high_quantiles_empirical_20261213.zip SHA256 c1a104cfa8946c175e96a14e11a7017fc579aa9b0e5ac4fafb6f556242527190,10 CRC-verified members (four actual permitted aggregates, report, audit, four tables/receipt). Reproduce OPENBLAS_NUM_THREADS=1 python audit.py INPUT_DIR OUTPUT_DIR. Main/Part I/manuscript unchanged.