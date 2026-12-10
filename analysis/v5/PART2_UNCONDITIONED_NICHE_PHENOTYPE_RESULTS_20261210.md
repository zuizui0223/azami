# Unconditioned climate and phenotype occupancy — completed A (2026-12-10)

Run [48465874485](https://github.com/zuizui0223/azami/actions/runs/48465874485), job148877635752, head3f7fb60b SUCCESS. Actual downloaded aggregate ZIP16363638749 independently opened; SHA256 ccac0c789d45929a450bc61c9acae19c936fd1442e47b3db16981947a3472e0f matches API, all seven CRCs pass, COMPLETE receipt. 161089 source observations, 297 support rows, 2013 successful space/weight comparisons, 671 complete three-space contrasts, 64 summary rows, four annual5 rows. No duplicate comparison keys. TV+overlap max error3.33e-16, full-weight volume/share/Jaccard identities <=2.22e-16; depth16 overlap means within all recorded replicate ranges. Numerical HDR mass .95000003-.95013506. No new fitting or independent source replication.

## Entire native versus entire introduced range, without core selection

| species | space | overlap record / observer / depth16 | target HDR share record | reference HDR share record | target/reference volume record | target mass in reference HDR record |
|---|---|---|---:|---:|---:|---:|
|CA|annual3|.248017/.247749/.219299|.507078|.488867|.964086|.686725|
|CA|flowering3|.504267/.471237/.436131|.673177|.744567|1.106049|.818307|
|CA|trait3|.954772/.953000/.547826|1.000000|.887858|.887858|.959193|
|CV|annual3|.380468/.380034/.269066|.378975|.655276|1.729074|.622187|
|CV|flowering3|.496316/.481996/.351499|.592878|.771329|1.300991|.794309|
|CV|trait3|.937607/.947698/.537101|.948377|.966654|1.019272|.946689|

Same 161089 complete raw observations across spaces, native standardized 3D axes, .5 Gaussian/.25 lattice. These are density/geometry estimates of observed distributions, not background-corrected niches. The unconditioned comparison resolves the previous concern that choosing annual-core exterior forces low annual resemblance. Trait minus annual overlap record .706755/.557140, observer .705251/.567663, depth16 .328527/.268035. Trait minus flowering .450505/.441291 record, .481763/.465702 observer, .111695/.185603 depth16. Depth16 averages four draws of 16 distinct observers per arm; absolute overlaps have finite-sample bias and are not equivalent to full data. Five-dimensional annual overlap .083274/.107365 record, .080874/.105447 observer, numerical ESS >=2153.66; dimensionality changes comparability and is not an ecological effect. No sampling CIs for this run. Original raw R hypervolume, ecospat and annual-exterior estimates remain distinct.

## Regional comparisons and native calibration
All 51 CA and 76 CV supported introduced TDWG3 comparisons have trait overlap exceeding both annual and flowering overlap with full record/observer weights. On identical depth-eligible roster (50 and 74 regions), the ordering persists in all 124 averaged-depth comparisons (not independent replicates). Mean values on this identical roster:
| species / comparison | groups | record annual/flower/trait | observer annual/flower/trait | depth16 annual/flower/trait |
|---|---:|---|---|---|
|CA intro vs native|50|.105778/.299816/.870230|.107707/.292906/.862712|.087186/.233126/.568641|
|CA native leave-region-out|40|.256898/.508952/.880750|.254250/.501035/.864471|.224426/.398024/.561432|
|CV intro vs native|74|.126930/.293000/.839878|.128094/.287111/.835535|.107935/.226995/.522169|
|CV native leave-region-out|37|.285551/.524531/.864987|.282739/.515251/.847940|.251616/.413552/.530436|

All full-depth native leave-region-out comparisons also show trait>annual and trait>flowering. Depth16 native CA 38/40 trait>annual,35/40 trait>flowering; CV36/37,27/37. Native regional controls are not matched climate/geography, not known ancestral or randomized invasion control. Native-to-native geographic heterogeneity also shows climate–phenotype asymmetry; no claim uniquely caused by introduction. Introduced region mean trait overlap remains near native-region calibration even though climate overlap lower. Split-observer signed crossproduct discrepancy means on same region support CA intro .671026/.287825/.003717, CA native .456426/.155656/.001511 (annual/flower/trait); CV intro .647637/.330498/.004013, CV native .421422/.145724/.002130. All corresponding regions have trait discrepancy smaller than either environmental discrepancy. Different kernel metric; not a bias-corrected TV or test. Full native disjoint observer halves overlap ~.95-.98 in all spaces, no evidence that annual space intrinsically cannot yield high overlap. Shared sampling, trait-space axis choice, photographic measurements and nonindependent region references still matter.

## Decision
A is successful and supports the distinct B question: how much *observed climate variance* lies within rather than between smoothed continuous phenotype neighborhoods? This is not the same as repeated climate-to-trait prediction, or a test of individual niches. Retain all previous nulls and support failures. B will use the same fixed native trait axes and Gaussian scale with a single probability-moment decomposition and an observer/geographic holdout diagnostic. No new threshold search or manuscript/main changes. 
