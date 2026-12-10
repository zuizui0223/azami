# Part II original climate covariance attribution — verified empirical completion

Run [48549311196](https://github.com/zuizui0223/azami/actions/runs/48549311196) SUCCESS, original execution 1fd1b553. Actual downloaded aggregate ZIP16408327628 SHA256 4aa3992e0f36a28879fa396840e7980b967a8278f17ff5734e1deee15a802c5c matches API; all seven members CRC pass. Read 59,520 covariance,11,904 PC comparison,59,520 attribution,992 mass,50 loading and16 D1 replay rows; all unique keys. Independently reconstructed full 5x5 PSD matrices, all three PC projections and signed contributions from saved loadings and covariance, max error1.78e-15; geographic component sums max1.241e-12. Reopened actual PR253 ZIP16405497682 SHA256 ee63265deb1fde4f6800965f58bc6884eb9d4532de7b1097a197b6ecca567423 and original D1 ZIP16369897679 SHA256 babc3757649f075fe21f65f9022076b9c48c01aa2e9fb2135d5c1ff6c7219143, all CRCs pass. All11,904 latent-PC component replay rows match to 3.065e-14, all896 state masses and96 summary common masses match to5.22e-15, all16 D1 replay rows exactly equal in audited columns. Same161089 observations, not independent biological replication.

## 1. Exact native PCA basis

Correlations of original standardized climate variables with PC2 (sign is arbitrary; species-specific PCA coordinates not interchangeable):

| Variable | CA | CV |
|---|---:|---:|
| BIO12 annual precipitation | .072771 | .033493 |
| BIO1 mean annual temperature | .343463 | -.198002 |
| BIO4 temperature seasonality | .076806 | -.280725 |
| BIO15 precipitation seasonality | .626623 | -.840838 |
| RSDS mean radiation | .922153 | -.841763 |

PC2 variance fractions CA .274437, CV .306941. Native unweighted PCA retained first3 fractions CA .898354 and CV .902979 (rounded). The CV PC2 is a combined seasonality/radiation axis, not simply a direct BIO15 axis. Original CHELSA source metadata retained; avoid interpreting BIO15 as mean dryness or seasonal precipitation amount.

## 2. Direct original-variable climate dispersion: common phenotype weights, same original PC3-availability-derived observation masses

Between TDWG3 within TDWG1 contribution to original-variable variance, introduced-minus-native, standardized by each species' own native SD. All original variables retained. 

| Species/background/weight | BIO12 | BIO1 | BIO4 | BIO15 | RSDS |
|---|---:|---:|---:|---:|---:|
| CA 200km record | .369953 | .013276 | -.089191 | 1.862413 | -.210464 |
| CA 200km observer | .415578 | .039732 | -.048928 | 1.917785 | -.254016 |
| CA full record | .397510 | -.012435 | -.072495 | 1.834669 | -.367367 |
| CA full observer | .432703 | .006355 | -.046860 | 1.867029 | -.433270 |
| CV 200km record | -.022081 | -.236299 | .142354 | 4.741909 | -.106640 |
| CV 200km observer | .009492 | -.178608 | .198265 | 4.592632 | -.134497 |
| CV full record | .013205 | -.157767 | .168958 | 5.402560 | .119339 |
| CV full observer | .043245 | -.106063 | .226603 | 5.253536 | .082700 |

**Both species, all 27 fixed hard joint categories, all four adjusted conditions**: positive intermediate-geography BIO15 variance change (108/108 per species), and positive total BIO15 variance change (108/108 per species). Raw (unadjusted) results also positive in every state and both weights for these two BIO15 components. Raw background duplicates are not independent. Within-TDWG3 BIO15 changes are not uniformly negative: positive states CA26–27/27, CV16–19/27 adjusted. Therefore the earlier multivariate within-region contraction in CV cannot be applied to every original climate axis. CA between-TDWG1 BIO15 increase in only0–1/27 adjusted states, CV25–26/27. 200km observer intermediate BIO15 variance CA .388623→2.306409, CV .706547→5.299179; ~5.93 and7.50 times respectively. No formal species-difference test; species-native variance units differ. This is dispersion of occupied climate among geographic group centroids, not a demonstrated change in environmental response, climatic tolerance, individual adaptation or historical divergence.

## 3. Why the PC2 change differs

Original recorded climate PC2 projection under the same masses; intermediate geographic component, common availability.

| Species/background/weight | Δ recorded PC2 | Δ latent smoothed PC2 (PR253) | Diagonal variance term | Cross-covariance term |
|---|---:|---:|---:|---:|
| CA 200km record | -.066293 | .240146 | .294928 | -.361221 |
| CA 200km observer | -.106816 | .213758 | .288718 | -.395534 |
| CA full record | -.231231 | .043476 | .216799 | -.448030 |
| CA full observer | -.290238 | -.007660 | .195141 | -.485378 |
| CV 200km record | 1.929413 | 2.208213 | 1.392139 | .537274 |
| CV 200km observer | 1.766236 | 2.051116 | 1.341796 | .424440 |
| CV full record | 2.455618 | 2.824657 | 1.660646 | .794972 |
| CV full observer | 2.284646 | 2.657175 | 1.607695 | .676952 |

CV pure BIO15 diagonal term 1.378592–1.621712, 66.04–78.05% of recorded PC2 intermediate net increment. BIO15×RSDS signed pair term +.726802 to+1.067017, while other pair terms partly offset. Intermediate covariance BIO15×RSDS itself increases +1.209301 to+1.775374 CV, decreases -.235031 to-.125282 CA. CA direct positive BIO15 diagonal contribution .382601–.399934 is offset by other diagonal/cross effects. CA raw recorded PC2 is not the same estimand as latent smoothed PC2. Record-coordinate values remain PC3-availability-weighted; differences from latent values reflect distinct coordinate measures, not a numerical failure. No physical causal attribution. Signed fractions can exceed 100%, terms need not be positive. 

## 4. Metric dependence of whole-range breadth

Five original standardized variable trace (unwhitened, actual record coordinates under original PC3-derived weights), common joint phenotype marginal weights. Adjusted total change CA +.535907 to+1.092734; CV +4.477076 to+5.542468. All four CA averages positive; positive state counts CA27/27 at both 200km weights, 24/27 record and22/27 observer full WCVP; CV27/27 in all four. CV intermediate-geography change +4.487285 to+5.546294, within-TDWG3 -.667095 to-.429651; CA intermediate +1.779883 to+2.070151, within mixed. Thus the previously observed nonuniform CA change is specific to whitened latent PC3 trace. Do not claim CA has no overall climate broadening or replace original PR250/251/253 estimands. A five-variable trace using masses derived from PC3 analogues is not five-dimensional common-availability matching, and species-specific native scaling/metric choice constrains direct comparisons.

## 5. Scientific interpretation and stopping point

A shared result is broad occupied precipitation-seasonality differentiation among regions across all measured floral states in CA and CV, with stronger dispersion in CV in its own native SD units. CV additionally shows strengthened covariation with radiation, whereas CA does not; this reconciles part of the different PC2 outcomes. This refines the question from generic climatic breadth to specific annual climate axes and their geographic organization. Neither higher nor lower mean BIO15, actual exposure during flowering, historical expansion, ecological fitting, adaptation, nor selective advantage follows from variance alone. Founder histories remain unresolved (PR249). Source weights, spatial coverage, unmeasured traits, available environment and photography remain alternatives. 
Parallel PR254 run48548999683 finished its data computations but failed final serialized replay when subtracting boolean columns (TypeError numpy boolean subtract); no artifact of its new matrices was published. PR255 independently succeeded and was fully audited here. No duplicate raw-source rerun of PR254 was initiated in this audit. Its unique latent off-diagonal/back-projected 5-variable covariance is not verified. 
No new empirical fit beyond completed PR255, no main, Part I, manuscript or original-estimator changes. Next distinct descriptive question, only if pursued: direct signed geographic centroids and region contribution decomposition of BIO15 and RSDS, using the same frozen climate-derived observation masses and preserving all regions, not a new model or scale search.
