# Verified absolute bee turnover distribution response — 2026-12-10 JST
Author-directed non-rarity test. Run 48438487731, job 148783548105, commit ca786b66: SUCCESS. Downloaded actual aggregate artifact 16351451381; SHA256 6d5315c64419f006e0e40426019db74bd7466f0cdee466c5e8dc29d26f5c1fc7 matches API, all ten ZIP CRCs pass. Source receipts verify 3369 species, 2647 eligible hexagons, 748 mapped plant hexes, 6859 positive-length branches; 161089 original joint observations and annual/flowering support assertions passed. 18 fold, 204 support, 2034 context, 3200 score, 2400 gain, 3000 mean-profile rows. Independent aggregate check: all gain = control score minus model score, maximum discrepancy 1.34e-15; full kernel loss equals mean of its two frequency-half losses to 1.34e-15. 1056 score and 792 gain rows have intervals. No protected record refit outside authorized runner.

The duplicate annual transfer preflight run 48435376895 also SUCCESS, artifact 16351031045 SHA256 93dbcb2cbe5ae4369d9295951ece8bd2f18ead0200ecae4bda5e26e64b36050c, 10 CRCs pass. Each of its ten decompressed members is byte-identical to original artifact 16348253727. Reproducibility, NOT independent evidence.

## Expanded support
| Species / domain | all eligible/evaluated | exterior eligible/evaluated | south all evaluated (blocks/hexes) | south exterior evaluated (blocks/hexes) |
|---|---:|---:|---:|---:|
| CA annual |12240/38|1145/9|37 (3/8)|9 (2/6)|
| CA flowering |38379/341|9704/192|339 (3/13)|192 (2/10)|
| CV annual |7307/7307|606/606|552 (7/23)|34 (5/8)|
| CV flowering |40397/40397|12544/12544|5306 (10/74)|1799 (9/51)|

CA North America leave-region-out training gate fails (annual 38 records/4 blocks, flowering 325/5). Do not infer general CA effects. CV flowering south exterior 1799/2399 (75.0%) vs annual relative-reweighting 26/2399 (1.08%); distinct support/model rules. Exact annual/flowering heldout intersection CV7253 all and25 south exterior. No direct comparison of own-support prediction errors as an annual-vs-flowering experimental effect.

## Primary joint kernel loss and paired gains
CV equal hex/observer weighting, native donor baseline then fixed residual ridge, adds absolute bee turnover one at a time. Loss smaller better; gains positive better. These finite kernel feature predictions are not exact TPDs or necessarily valid embedded probability distributions. All intervals conditional spatial-block pointwise.

| CV flowering scope | native donor | climate/geo/context | plus taxonomic | plus phylogenetic |
|---|---:|---:|---:|---:|
| all (40397,28 blocks) |.882103|.979209|.982033|.984455|
| exterior (12544,24) |.868528|.968258|.970840|.972815|
| south all (5306,10) |.860665|.876166|.876655|.877331|
| south exterior (1799,9) |.853291|.865864|.866259|.866057|

CV flowering all gain vs baseline correction: tax -.002825 [-.006128,-.001108], phylo -.005246 [-.009147,-.002751]; south all tax -.000489 [-.001172,-.000087], phylo -.001165 [-.002663,.000568]; south exterior tax -.000395 [-.000768,.000104], phylo -.000192 [-.001296,.001738]. Equal-record-within-hex sensitivity same direction. The correction itself worsens relative to native donor alone: all -.097106 [-.119352,-.057744], south -.015501 [-.020429,-.011141], south exterior -.012573 [-.020324,-.004945]. CV annual exterior phylo gain +.026150 [.001713,.042389] vs correction (record +.025673 [.001979,.042326]), but native donor .914092 versus corrected+phylo 1.542198; no improvement over simple reference and flowering counterpart negative. Keep this positive secondary contrast explicitly; no new search/selection of scopes or kernels. CV flowering mean residual in south all chroma -.104092 [-.168660,-.007821], angle +.003039 [-.072050,.069996], outline -.032869 [-.076521,.050817]; all three uncertain for south exterior. Not a fitness or pigment effect.

## Biotic discontinuity
CV flowering all (eligible same as evaluated) absolute donor-weighted Simpson turnover taxa .901216 [.874943,.936698], phylogenetic .536379 [.494477,.601356]. South .972906 [.958087,.981187] / .670571 [.621583,.705098]; north .878157 [.836573,.904575] / .493344 [.432397,.530006]. South exterior .978152 [.966150,.984996] / .670562 [.622380,.712883]. No direct matched north-south difference test. Smaller branch turnover than taxonomic turnover is descriptive, not evidence of functional substitution. Published potential bee maps partly climate-derived, not actual local interactions.

## Decision
No generalizable increment in distribution prediction under this fixed leave-TDWG-out residual correction. Large southern CV support now achieved; lack of support is no longer the only explanation for the predictive null. Still cannot rule out local association or discontinuous regional effects: heldout extrapolation and simple fixed ridge can fail despite heterogeneous responses. Do not add another rarity or ridge specification. User's original question about biogeographic boundaries is a distinct matched within-introduced comparison: compare whole observed trait distributions for cross- vs within-realm pairs with an identical anchor and comparable climate/geographic displacements, independent observer split; support-first, no direction assumed. No causal inference, no changes to R3/R4, manuscript or main.
