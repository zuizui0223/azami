# Direct whole-region resemblance: verified results and Part II reporting disposition — 2026-12-10

## Verified execution and coverage
Run [48458909204](https://github.com/zuizui0223/azami/actions/runs/48458909204), head 7800175f, job148853993647 SUCCESS. Downloaded actual aggregate ZIP16360698197 and independently computed SHA256 c17f817bb1341cb297bdf615c9cac3bf93400f399c7c1385ecd3134c558ca729, matching API; all seven CRCs pass. COMPLETE receipt. Read all 226380 regional pair rows,278 support rows,5138 summaries,2226 comparisons,84 common-bin summaries,504 deletion rows. All 32340 pair×weight sets contain exactly seven subsets, zero duplicate keys, zero monotonicity violations, TV+overlap max error2.22e-16. Depth16 ESS exactly16 at both endpoints, replicate means between stored min/max; record split-eligible and depth16 pair rosters exactly identical. Recomputed common-bin delta means with max error1.50e-16. This validates existing output, not independent source replication.

| species/range | all records | all TDWG3 | eligible regions | eligible records | depth16 regions | records in depth16-eligible regions |
|---|---:|---:|---:|---:|---:|---:|
|CA native|45875|71|45|45712|40|45573|
|CA introduced|40577|60|51|40493|50|40471|
|CV native|30560|57|39|30448|37|30392|
|CV introduced|44077|90|76|43945|74|43899|

161089 total eligible source observations; 211 supported botanical-region/range units contain 160598 observations (99.70%), 201 depth-eligible units contain 160335. Full-weight 11115 unique regional pairs, CA4560 (NN990/II1275/NI2295), CV6555 (741/2850/2964). Identical split/depth roster10110 (CA4005, CV6105). Broad botanical regions and range units not equal-sized populations or independent evolutionary replicates. All original observations within a supported region enter the full record and observer KDEs; no geographic cell aggregation or weights. Numerical feature lattice h=.5 and step=.25 retained from Part I.

## Unstratified resemblance
Full record weight mean joint TPD overlap NN/II/NI CA .804350/.822405/.808044, CV .795388/.782239/.782347. NI refers to individual regional distributions, not the full pooled native reference used in R3 or atlas. Different numbers of region pairs and distance/climate distributions (mean NN/II/NI geographic RMS chord equivalent CA3223.83/3921.17/8482.55 km; CV2234.38/5832.80/8720.94 km). Do not treat these as matched comparisons. Same split-eligible roster record NN/II/NI TV CA .16818/.16812/.17458, CV .19221/.21224/.20890. Removing sparse regions changes CA apparent II advantage.

## Common geographic/annual-climate bins
Primary full record, observer sensitivity and fixed equal-depth comparison. Equal weight to each jointly supported geographic×annual W1 bin, each bin requiring >=20 pairs and >=8 endpoints per type; pair weights equal within bin. Below are same depth-eligible roster results for all three methods, NOT individually exact distance or climate matches or inferential estimates.
| species | method | bins | NN/II pairs | mean TV NN/II | delta II-NN | signed split-observer crossproduct delta |
|---|---|---:|---|---|---:|---:|
|CA|record|6|574/937|.156387/.162458|+.006072|+.000350|
|CA|observer|6|574/937|.176507/.172495|-.004012|-.000194|
|CA|depth16|6|574/937|.435719/.428021|-.007698|NA|
|CV|record|7|593/1631|.189573/.208615|+.019043|+.000379|
|CV|observer|7|593/1631|.211244/.222404|+.011160|+.002634|
|CV|depth16|7|593/1631|.460314/.486314|+.026000|NA|

All-supported regional pairs, without restricting to depth-eligible: CA record delta+.007086 (7 bins,827/989), observer-.008204; CV record+.016601 (7 bins,657/1717), observer+.004146. Same-depth comparisons average four fixed draws of 16 distinct observers (eight per global half, one observation per observer); absolute overlap is not comparable to full data without finite-depth effects. Mean distance residual II-NN on same split roster CA -165.83 km and annual W1 -.061998, CV +322.20 km and +.064850; flowering W1 +.040296/+.041287. Thus the bin balance is imperfect. Also shared observers across regions and repeated endpoints; no p-values or confidence intervals.

| subset | CA record/observer/depth16 delta TV | CV record/observer/depth16 delta TV |
|---|---|---|
|angle|-.003323/-.006865/-.005997|+.002080/-.003673/+.009342|
|chroma|-.000401/-.004637/-.002614|+.001376/+.008144/-.000941|
|outline|+.006495/+.000087/-.003826|+.014081/+.006876/+.005253|
|angle+chroma|+.003136/-.002642/-.003316|+.005717/+.002691/+.015161|
|angle+outline|+.002670/-.004491/-.010407|+.013123/+.007207/+.014527|
|chroma+outline|+.005482/-.002369/-.005261|+.014563/+.012174/+.010829|
|joint|+.006072/-.004012/-.007698|+.019043/+.011160/+.026000|

CA equal-depth joint difference negative in 5/6 bins, record and observer each 3/6 negative; CV equal-depth positive 7/7, record 5/7 positive, observer 4/7 positive. Valid identical-bin continent deletions CA3/5, CV4/7, other deletions lose support. CA same-roster record delta range +.005933 to+.021764, observer -.004219 to+.013607, depth16 -.007579 to-.006044. CV corresponding +.017946 to+.025434, +.009379 to+.019076, +.025733 to+.026552. These are conditional sensitivity ranges, not uncertainty intervals; not all possible omissions supported. Joint TV >= marginal TV by definition; no inferred module interactions or statistically significant contrasts. CA relative direction weak and metric-sensitive; CV overall point estimates suggest more differentiation rather than universal homogenization, with small magnitude, residual context imbalance and no inferential comparison. Independent-observer crossproduct difference not consistently negative in CA. Neither result identifies convergent trajectories or independent parallel adaptation.

## Final exploratory reporting disposition
- R3 central evidence: original 1-degree-cell R hypervolume retained as historical comparison, raw 161089-observation R fit and same-cohort TPD are now preferred descriptive presentation in response to author's raw-data request. Preserve exact definitions and numerical-budget limits. Raw annual-core-exterior N-X trait directional sharing .978014/.973947 and same-cohort trait density overlap .950650/.956007; annual3 .064516/.089659, observation-month flowering3 .477328/.412677. Annual-core-exterior selection partly determines annual low overlap. Regional stability crosswalk, raw vs prior cell fit differences, non-equivalence of mass/volume/point inclusion, and observed appearance vs calibrated anatomical traits all retained. Whole native vs whole introduced record-weight TPD .955597/.937188, separate estimand; full regional N-I overlaps not these pooled overlaps. No claim of complete unprecedented climate or demonstrated adaptive capacity.
- R4 central evidence: broad repertoire sharing does not establish identical probability distributions or geographic organization. Use whole-range module projections and raw variance/semivariance summaries alongside all signs of the direct region comparison. CA absolute raw differences across 10–5000 km smaller mostly because whole-range total variance smaller, not a robust reduction in proportional distance differentiation. CV has different pattern. Local maximin TPD CA smaller (5.41% source coverage), broad direct whole-region CA contrast not consistently smaller after common bins and weights; do not promote old spatial homogenization inference. CV common-bin joint TV slightly larger under three methods; not a causal, significant species contrast or consistent increase in all bins. Keep previous cell variance partition as scale sensitivity, not primary evidence. Historical R4 local signed frequency/CDF and CV low-chroma evidence remain distinct exploratory estimates, all Holm failures and observation/measurement limitations retained.
- Mechanism exploration: annual/flowering/geo/biome/bee transfer tests and source/common-support failures, isolation analyses, rarity and finite-depth sensitivities remain supplement. No consistent predictive mechanism. No direct genetic founder effect, fitness, actual evolutionary convergence/parallelism, adaptive rate or absence of climatic effects inferred.
- Scientific conclusion: extensive sharing of contemporary native capitulum phenotypic repertoires despite environmental displacement; species- and scale-dependent differences in distribution and geographic organization rather than a uniform convergent response. Direct region comparison is completed and stops current exploratory analysis. No additional model or threshold search. This is a retrospective reporting proposal/decision record, not a preregistered or independent confirmatory result. No main, author manuscript or formatted SI edits; any manuscript integration should preserve all uncertainty and author approval.
