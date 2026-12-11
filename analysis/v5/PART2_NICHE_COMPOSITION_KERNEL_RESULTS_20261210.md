# Part II four-mixture decomposition — verified completion (2026-12-10 JST)

Fixed design c9da6a7cd043ca0bc0ee61d55ee517524973a293, implementation f3f2fa676c374c074247262341072710129f29b2, execution 1f21990badaf5ce893bf600280770e04bbb77895. Run48534902790 job149111562967 SUCCESS; actual downloaded artifact16400753070 SHA256 664f286bacb9539ef5a93a6551b278fb39da1ba2a343f056ddc7ed8cbabeac56 matched API, all three CRCs pass. COMPLETE receipt, exact161089 records,64 metric rows/88 columns,16 D1 replay rows; unique keys, finite numeric entries. Independently reopened actual original v0.2 ZIP16395557709 SHA256 68e15395cb0ffff9250c7409d34f4aac1e9e96cd13968e4be3dcb17ff6421266, three CRCs pass. All64/16 corresponding rows joined exactly. Maximum numeric original v0.2 metric difference5.3291e-15, D1 replay-table difference5.7593e-16. Recomputed all signed decomposition, endpoint and variance-partition identities, max1.832e-15; no composition TV cap violation, no triangle violation. Receipt independently reports exact D1 replay<=6.67e-16. Source-run and aggregate verification, not a second independent raw-data fit or biological measurement validation.

## Four exact observed-distribution mixtures

First index is phenotype-state marginal weights, second is phenotype-conditioned occupied climatic distribution. NN = actual native, IN = introduced phenotype weights with native kernels, NI = native phenotype weights with introduced kernels, II = actual introduced. Common availability, original annual3 lattice, original two backgrounds and full weights, two fixed soft-state widths. These are hypothetical mixtures of empirical conditional distributions, not actual interventions, forecasts, ancestral populations or causal effects. Covariance trace measures distributional climate breadth in the original scale, not geographic area or physiological tolerance.

| Species | Background | Weight | h | NN | IN | NI | II | Delta | Composition term | Conditional term |
|---|---|---|---:|---:|---:|---:|---:|---:|---:|---:|
|CA|200km|record|.6|4.507475|4.511762|4.976434|4.985733|.478257|.006793|.471465|
|CA|200km|record|1.2|4.507475|4.507101|4.984284|4.985733|.478257|.000537|.477720|
|CA|200km|observer|.6|4.704649|4.698825|4.945670|4.947885|.243235|-.001805|.245040|
|CA|200km|observer|1.2|4.704649|4.700326|4.948649|4.947885|.243235|-.002544|.245779|
|CA|full WCVP|record|.6|4.792203|4.793358|4.886802|4.894938|.102735|.004645|.098090|
|CA|full WCVP|record|1.2|4.792203|4.790721|4.893669|4.894938|.102735|-.000106|.102842|
|CA|full WCVP|observer|.6|5.037278|5.025329|4.828113|4.827078|-.210200|-.006492|-.203708|
|CA|full WCVP|observer|1.2|5.037278|5.030702|4.828563|4.827078|-.210200|-.004030|-.206169|
|CV|200km|record|.6|4.326190|4.322437|5.936787|5.891086|1.564896|-.024727|1.589623|
|CV|200km|record|1.2|4.326190|4.327934|5.907940|5.891086|1.564896|-.007555|1.572451|
|CV|200km|observer|.6|4.389956|4.369911|5.775943|5.735034|1.345078|-.030477|1.375555|
|CV|200km|observer|1.2|4.389956|4.386390|5.749304|5.735034|1.345078|-.008918|1.353997|
|CV|full WCVP|record|.6|4.395620|4.391559|6.552357|6.504986|2.109366|-.025716|2.135082|
|CV|full WCVP|record|1.2|4.395620|4.396930|6.522527|6.504986|2.109366|-.008116|2.117482|
|CV|full WCVP|observer|.6|4.442685|4.423216|6.394132|6.350340|1.907655|-.031630|1.939285|
|CV|full WCVP|observer|1.2|4.442685|4.439109|6.365515|6.350340|1.907655|-.009376|1.917030|

All eight CV adjusted composition terms negative; magnitude only .384763–2.265800% of observed positive breadth difference, corresponding conditional term 100.384763–102.265800% of net difference (signed decomposition can exceed 100%, not fraction of causal explanation). The individual native-kernel composition path sometimes has a small positive value, so distinguish symmetric signed result from a universal contraction by every path. CV raw eight rows also show negative composition term -.020512 to -.007516 against net +3.440408 to +3.490561. Raw duplicates across backgrounds are exact same observed climate margins, not replication. Primary CV adjusted within-state increment +1.557618 = composition -.025988 + conditional +1.583606 (between-centroid increment .007278 = .001261+.006017). CA adjusted total breadth changes -.210200 to+.478257, composition terms -.006492 to+.006793; no uniform climate breadth expansion. All16 adjusted introduced settings are partial common-availability support, and all state results are for a coarse finite soft representation.

## Density displacement (not variance)

Primary common-availability record/h=.6 climate TV CA .523422 and CV .323615. Symmetric composition signed-vector norm .002039/.004808, conditional signed-vector norm .523273/.324440. Across all adjusted introduced rows, composition norm .000522–.004881; the norm relative to net TV CA .100749–.389598%, CV .444371–1.485588%. Norms not additive, these are relative magnitudes only. Every composition norm and both path TVs <= marginal trait TV by the standard contraction inequality. Triangle gaps nonnegative (minimum over all64 .0000461492). Across all64 max inverse phenotype weight ratio 1.338983; mass in ratio>20 zero. Thus no extreme state-weight ratios in this fixed whole-range representation. This does NOT validate arbitrary counterfactual transport or prove absence of fine-scale sorting. Native split observer references also exhibit primarily conditional displacement, but adjusted climate breadth differences smaller (CA .097619–.098739; CV -.022655 to+.014316), not a matched ecological null or significance test.

## Scientific interpretation

Observed climate breadth and climate density displacement are not reproduced by changing weights of these measured phenotype states alone. Climate broadening in CV is carried by differences in the observed climatic distributions conditional on the same soft phenotype states, not by an increase in segregation among their climate centroids or by changing only their frequencies. This extends v0.2 and clarifies the original B law-of-total-variance result: the within-state increment itself could have arisen from changed weights, but here the explicit four-mixture arithmetic shows it does not. The result concerns the observed joint distribution after fixed background reweight, not actual changes in individual tolerance, causal climate filtering, adaptive evolution, redundancy of all functional traits, or origin of new phenotypes. Conditional kernels can differ because of geography, unmeasured traits, origin populations, phenology, and photography. Current native is not an ancestral measurement. Soft membership may conceal fine-scale segregation; original raw and adjusted support and negative outcomes retained. PR241/243 CV seasonal frequency localization, PR248 partial observer reproducibility, PR249 unknown-source bounds and PR245/247 CA source/angle findings are distinct complementary descriptive questions, not contradictory to the broad annual-climate result. No new inference of selection, no formal intervals, no original estimators, Part I, figures, main or manuscript changes.

## Next distinct check
Retain original finite soft-state result. A pre-fixed hard phenotype category sensitivity using the original native q20/q80 events (low/middle/high, their joint combinations) on the exact same common-availability climate distributions can distinguish broad occupancy across most phenotype categories from broad soft-kernel smoothing. Report absent states, shared masses, finite effective support, statewise breadth changes and the weighted positive/negative conditional increments. No new thresholds or favorable state selection. This is a sensitivity of representation, not a search for another model or a new causal mechanism.
