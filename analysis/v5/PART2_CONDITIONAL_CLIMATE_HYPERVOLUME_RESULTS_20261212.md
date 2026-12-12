# Part II — paired continuous phenotype-conditioned climate hypervolumes: verified results (2026-12-12)

## Execution and independent aggregate audit
Run 48963188869, both jobs SUCCESS after the previously documented dependency repair. Actual whole artifact16612029037 SHA256 d8c83125568a0e6c634546629ac3917232ee0caf6cde43f0b5abb8ee1957219f and regional artifact16612470778 SHA256 7fcf0512446a2e27c943e8bfd0290c89a0ae40b876c04647a61e1c6864c3adf4. Both reopened along with actual PR218 A, D1 and PR253 continuous references; all five hashes/CRCs verified. Independent aggregate audit: 38,867 numerical checks, max error1.399e-14, 128 whole and3216 regional rows, 215 comparison keys, exact201-region roster, 1672 pooled stratum rows, 410 paired marginal comparisons, 28 gain/loss contrasts. No independent raw refit. Companion azami_PR288_conditional_hypervolume_verified.zip SHA256 c4bf24700c36532364fdba55725e4971e168d1d1b825da8555269cbc10af74c2; 12 members, actual five input ZIPs, executed audit.py, complete tables and Japanese report.

## Whole-range conditional geometry
Fixed original 161089 records; trait3 and annual PC3, h=.5/step=.25/HDR95. Two fixed quadrature replicates at64 nodes, common smoothed trait mass. Pool additive metrics across supported nodes, not hard morph categories. Bounds below concern sampled quadrature nodes with unsupported values treated as unknown, NOT exact continuous-field identification bounds or sampling CIs. Depth16 volume-broader fraction averages node-by-draw indicators (four draws), not signs of averaged per-node volumes.

|Species|Weight|Background|Supported/128|Volume ratio|Expansion fraction lower–upper|
|---|---|---|---:|---:|---:|
|CA|record|none|128|.969329|.171875–.171875|
|CA|record|buffer200km|128|.980511|.117188–.117188|
|CA|record|full WCVP|128|.912670|.054688–.054688|
|CA|observer|none|125|.937841|.093750–.117188|
|CA|observer|buffer200km|126|.965718|.117188–.132812|
|CA|observer|full WCVP|126|.896045|.046875–.062500|
|CA|depth16|none|125|1.110835|.572266–.595703|
|CV|record|none|126|1.731580|.984375–1|
|CV|record|buffer200km|126|1.124140|.984375–1|
|CV|record|full WCVP|126|1.110773|.976562–.992188|
|CV|observer|none|128|1.791044|1–1|
|CV|observer|buffer200km|125|1.125749|.953125–.976562|
|CV|observer|full WCVP|125|1.118288|.968750–.992188|
|CV|depth16|none|128|1.526994|.933594–.933594|

CA full-data contraction reverses at depth16; do not call it robust contraction. Raw record average replacement, positive net expansion and contraction components (native conditional volume scale) CA .476705/.011910/.042581; CV .354530/.731580/0. CV adjusted average volume increase 11.08–12.57%, sampled expansion fraction lower bounds 95.31–98.44%. Background correction and equal depth are separate sensitivities, not simultaneous standardization. D1 common background represents partial availability support, not fundamental niche or historical novelty.

## Frequency versus conditional breadth
CV record gain/loss conditional volume ratios raw1.66760/1.77654, buffer1.10431/1.13405, full1.09693/1.11873. All weight/background pooled gain and loss means >1. Loss-minus-gain volume ratio positive9/12 full-data replicate specifications (range -.027419 to+.129095), whereas loss-minus-gain climate trace difference positive12/12 (+.263985 to+.527632). Broadening is not restricted to density-gain neighborhoods; do not infer universal inverse volume–frequency association, historical decline, or fitness.

## Comparison against unconditioned climate geometry (PR218 A)
Raw record conditional/marginal volume ratios CA .969329/.964086, CV1.731580/1.729074; conditional-minus-marginal TV +.00367/+.00526. Observer volume differences +.01660/+.03179, TV differences +.00300/+.00955. Depth16 ratios differ more (distinct draws); do not treat these comparisons as equivalence or matched causal effects. Much of the full-range climatic contrast remains at similar continuous phenotype coordinates; fixed smoothing and measurement error can attenuate sorting.

## Regional scale and native controls
|Species/status|Any supported regions / roster|Median conditional volume ratio full/depth16|Median conditional-minus-marginal ratio full/depth16|
|---|---:|---:|---:|
|CA introduced|44/50|.17648/.38062|-.00396/+.01237|
|CA native LOO|36/40|.24807/.46184|-.00743/-.01171|
|CV introduced|58/74|.21132/.40173|-.01275/+.00073|
|CV native LOO|32/37|.25838/.46511|-.01480/-.00041|

All102 supported introduced regional mean ratios below1 at full depth;98/102 below1 at depth16. Native controls68/68 and65/68 respectively. This compares a single recipient region with the whole native range (native holdout versus remaining native range), not equally sized pre/post recipient niches. Median quadrature support introduced CA70.31%, CV48.44%; full32-node support only2/50 and1/74. Do not infer absence of local niche expansion or causal aggregation. Consistent with PR253 regional-centroid variance decomposition, but no direct decomposition of hypervolume into geographic contributions has been estimated. All unsupported cases retained.

## Disposition
R3 remains geometry of climate versus observed continuous floral morphospace. Candidate R4 emphasizes climate HDR differences at common continuous phenotypes, especially CV broadening on both density-gain and density-loss neighborhoods. PR287 internal TV partition becomes supporting evidence. CA volume direction depth-sensitive, shared shapes, partial availability, measurement uncertainty, source ancestry and fitness unresolved. No significance, adaptation or equivalence claim; no more model/threshold search, no Part I/main/manuscript change.