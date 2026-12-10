# Continuous trait-conditioned geographic breadth: aggregate bounds (2026-12-10 JST)

Author continuation: annual climate, equal record weights, continuous phenotypes rather than low/middle/high classes. Existing continuous geographic method validated in c76853d. Latest PR252/253 hard-category geographic decompositions are verified but cannot identify the continuous phenotype x geography joint field. The prior separate PR246 v0.3 source restoration HTTP403 remains unresolved; no retry, permission change, alternate privileged route or private record export. Instead derive a distinct partial-identification result from two authorized completed aggregate artifacts.

Code 8ddaa83, workflow 385a12c. First run48549064175 failed at pandas Series attribute collision: column "between" resolved to a method. Source hash/CRC and preliminary numerical checks succeeded before failure. Fixed column indexing only in 8948b428, no change of estimands or criteria. [Replacement run 48549236669](https://github.com/zuizui0223/azami/actions/runs/48549236669), job149161466310 SUCCESS. Source-free tests, archive and numerical checks passed. Inputs PR218 B 16362914964 SHA256 73d9c9b1bf14fc9b680a849d3caa2f531ef8a1a82649720564958d5c7091ffb3 (1568 variance rows), PR252 16404293462 SHA256 d689d5ded5aa47eabf4cd5c30b51a7cb3de3394b58b73fe528037a9c378c9066 (448 metric rows). Both original COMPLETE receipts and ZIP CRC checked in runner. Same161089 original records. 28 bounds, 8 raw-scale replay rows. New artifact16406167268, API SHA256 8ce05fd080d69a60bd206b2d5607bf1e963cabf65e279e9fd8fe4c31a4ea7950,4253 bytes; actual job logs read; new output ZIP not independently reopened.

## Estimand and proof
Let E denote original native-scaled annual PC3 at observed coordinates, T the PR218 B continuous Gaussian phenotype neighborhood (h=.5, quadrature .25, not a discrete biological category), G either original TDWG1 or TDWG3. V is tr Cov(E), B_T=tr Cov(E[E|T]), B_G=tr Cov(E[E|G]), W_T=V-B_T. Define G_T=E_T tr Cov(E[E|T,G]|T), and W_TG=E tr Cov(E|T,G). Exact W_T=G_T+W_TG, and conditioning on both T,G cannot increase integrated residual variance. Thus
max(0,B_G-B_T) <= G_T <= W_T,
0 <= W_TG <= min(W_T,V-B_G).
Subtract armwise intervals conservatively for introduced minus native. These are valid plug-in deterministic bounds, not confidence intervals or necessarily sharp given additional unobserved joint constraints. Each arm averages over its own observed trait density; not common-phenotype reweighting. Geography labels reused and not independent. No ecological equivalence/causality.

PR252 raw climate lattice has mass-conserving trilinear deposition, symmetric Gaussian smoothing and padded support; per-record climate means equal original coordinates. Its geography_first_region is the unconditional geography centroid trace; it does not depend on hard phenotype grouping. Removing the within-record computational kernel trace from latent total exactly recovers B's raw coordinate total (max replay 1.732e-14). The analysis uses raw unadjusted climate distribution only, not a common-availability adjusted continuous distribution. No hard phenotype categories enter these bounds.

## All fixed projections
|Species|Geography|Continuous trait subset|Native G_T lower–upper|Introduced G_T lower–upper|Delta G_T lower–upper|Introduced share lower|Delta W_TG lower–upper|
|---|---|---|---|---|---|---:|---|
|CA|TDWG1|chroma|0.510988–2.992989|0.080838–3.358697|-2.912151 to 2.847709|2.407%|-2.482001 to 3.277859|
|CA|TDWG1|angle|0.515426–2.997427|0.082434–3.360294|-2.914992 to 2.844868|2.453%|-2.482001 to 3.277859|
|CA|TDWG1|outline|0.514885–2.996885|0.082291–3.360151|-2.914594 to 2.845266|2.449%|-2.482001 to 3.277859|
|CA|TDWG1|chroma+angle|0.507976–2.989977|0.079439–3.357298|-2.910538 to 2.849322|2.366%|-2.482001 to 3.277859|
|CA|TDWG1|chroma+outline|0.506636–2.988637|0.078486–3.356346|-2.910150 to 2.849710|2.338%|-2.482001 to 3.277859|
|CA|TDWG1|angle+outline|0.512085–2.994086|0.080761–3.358621|-2.913324 to 2.846536|2.405%|-2.482001 to 3.277859|
|CA|TDWG1|chroma+angle+outline|0.502296–2.984296|0.074026–3.351886|-2.910270 to 2.849590|2.208%|-2.482001 to 3.277859|
|CA|TDWG3|chroma|1.931876–2.992989|2.134372–3.358697|-0.858616 to 1.426821|63.548%|-1.061113 to 1.224325|
|CA|TDWG3|angle|1.936314–2.997427|2.135969–3.360294|-0.861458 to 1.423980|63.565%|-1.061113 to 1.224325|
|CA|TDWG3|outline|1.935772–2.996885|2.135826–3.360151|-0.861060 to 1.424378|63.563%|-1.061113 to 1.224325|
|CA|TDWG3|chroma+angle|1.928864–2.989977|2.132974–3.357298|-0.857003 to 1.428435|63.532%|-1.061113 to 1.224325|
|CA|TDWG3|chroma+outline|1.927524–2.988637|2.132021–3.356346|-0.856616 to 1.428822|63.522%|-1.061113 to 1.224325|
|CA|TDWG3|angle+outline|1.932972–2.994086|2.134296–3.358621|-0.859789 to 1.425648|63.547%|-1.061113 to 1.224325|
|CA|TDWG3|chroma+angle+outline|1.923183–2.984296|2.127561–3.351886|-0.856735 to 1.428702|63.474%|-1.061113 to 1.224325|
|CV|TDWG1|chroma|0.247477–2.990240|0.864164–6.468044|-2.126077 to 6.220567|13.361%|-2.742763 to 5.603880|
|CV|TDWG1|angle|0.256183–2.998946|0.884902–6.488782|-2.114044 to 6.232600|13.637%|-2.742763 to 5.603880|
|CV|TDWG1|outline|0.254695–2.997459|0.883193–6.487073|-2.114266 to 6.232378|13.615%|-2.742763 to 5.603880|
|CV|TDWG1|chroma+angle|0.245599–2.988363|0.859836–6.463717|-2.128527 to 6.218117|13.303%|-2.742763 to 5.603880|
|CV|TDWG1|chroma+outline|0.243823–2.986586|0.858637–6.462518|-2.127949 to 6.218695|13.286%|-2.742763 to 5.603880|
|CV|TDWG1|angle+outline|0.252595–2.995359|0.880224–6.484104|-2.115135 to 6.231509|13.575%|-2.742763 to 5.603880|
|CV|TDWG1|chroma+angle+outline|0.239621–2.982385|0.851264–6.455144|-2.131121 to 6.215523|13.187%|-2.742763 to 5.603880|
|CV|TDWG3|chroma|1.869619–2.990240|5.007806–6.468044|2.017566 to 4.598425|77.424%|-1.120621 to 1.460238|
|CV|TDWG3|angle|1.878325–2.998946|5.028544–6.488782|2.029598 to 4.610457|77.496%|-1.120621 to 1.460238|
|CV|TDWG3|outline|1.876838–2.997459|5.026835–6.487073|2.029377 to 4.610236|77.490%|-1.120621 to 1.460238|
|CV|TDWG3|chroma+angle|1.867742–2.988363|5.003478–6.463717|2.015116 to 4.595975|77.409%|-1.120621 to 1.460238|
|CV|TDWG3|chroma+outline|1.865965–2.986586|5.002279–6.462518|2.015693 to 4.596552|77.405%|-1.120621 to 1.460238|
|CV|TDWG3|angle+outline|1.874738–2.995359|5.023866–6.484104|2.028507 to 4.609367|77.480%|-1.120621 to 1.460238|
|CV|TDWG3|chroma+angle+outline|1.861764–2.982385|4.994906–6.455144|2.012522 to 4.593381|77.379%|-1.120621 to 1.460238|

CV all seven continuous projections have strictly positive TDWG3 conditional-geographic breadth-change lower bounds (2.012522–2.029598). Joint T: W_T increases 2.982385 to6.455144, net3.472760; G_T native [1.861764,2.982385], introduced [4.994906,6.455144], delta [2.012522,4.593381]. At least77.3787% of introduced within-phenotype climate trace is between TDWG3 centroids at fixed smoothed phenotype. The increment is at least 57.951% of observed net W_T increment (lower-bound ratio; upper may exceed100% if W_TG declines). W_TG delta still spans zero [-1.120621,+1.460238]; no conclusion about local broadening or contraction. CA TDWG3 delta bound spans zero for every projection, as does TDWG1 for both species. The guarantee is specific to CV, fine botanical-region geography, unadjusted observed climate, continuous smoothed phenotype representation. It neither establishes local physiological niche change nor identifies pointwise density-breadth curves or adjusted continuous geographical components.

The previous PR252/253 hard-state common-availability finding is complementary but uses a distinct estimand. Avoid combining their adjusted local contraction with this raw continuous bound. The unresolved empirical step is direct evaluation of the continuous trait x region moment fields using the authenticated record-level joint data in a user-authorized environment, or a sufficient authorized aggregate. No main, manuscript, Part I or original estimator changes.
