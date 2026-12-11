# ITV–climatic breadth: axis-specific conditional centroids and simultaneous restriction (2026-12-11)

Author correction: explain the concrete relationship between ITV and climatic breadth, not further manuscript integration. S2 only, annual climate, record weighting, original native standardization. No new model selection, observer/month adjustment, S1, external meta-analysis, main or manuscript changes.

## Completed aggregate-only extension
Actual B archive16362914964 SHA256 73d9c9b1bf14fc9b680a849d3caa2f531ef8a1a82649720564958d5c7091ffb3 independently reopened; all CRCs pass, COMPLETE161089 source observations. Original1568 variance rows,168 whole-range annual5 record rows covering seven nonempty trait projections, two species, two ranges and five axes plus trace. For every axis define v(S)=Var(E[E_axis|Z_S])/Var(E_axis), v(empty)=0. Because each projected distribution is a marginal of the original product-kernel joint distribution, nested conditional-centroid variances cannot decrease. All archived subset monotonicity and denominator identities checked. Shapley allocation averages each trait's incremental v(S) over all six permutations. All24 species/range/axis allocations sum to v(all); absolute identity error <1e-10. This is a descriptive allocation of conditional-mean variation, not causal variance attribution, all nonlinear dependence, or estimation of tolerance. No new raw fit.

CV introduced, percentage of respective climate-axis variance:
|Climate|Chroma|Angle|Outline|Total conditional-centroid share|
|---|---:|---:|---:|---:|
|BIO1|.37981|.03650|.05932|.47563|
|BIO4|.77407|.07196|.11948|.96551|
|BIO12|.12890|.03954|.04444|.21288|
|BIO15|.51029|.07707|.12408|.71143|
|RSDS|.47638|.12394|.10513|.70545|
|Annual5 trace|.47634|.07380|.10398|.65412|

Annual5 total conditional centroid shares CA native .58769%, introduced .26544%; CV native .66284%, introduced .65412%. The small centroid fractions do not prove that all conditional climate distributions are equal or that floral ITV has no function. Shapley scores allocate only observed conditional-centroid differences. Local annual5_conditional_mean_attribution.csv and receipt supplied.

## Direct joint-window continuation
Previous scalar restriction used smoothed lattice coordinate Z. It did not necessarily reduce recorded trait variation of the original contributing records by the same fraction. Avoid repeating that conflation. Fixed design [27360ec4](https://github.com/zuizui0223/azami/blob/27360ec436794988ca7e8aef3fefcc7a3557784c/analysis/v5/ITV_JOINT_WINDOW_CLIMATE_BREADTH_DESIGN_20261211.md): all 27 centers and 3 halfwidths (.25,.5,1) jointly for chroma/angle/outline, own smoothed, shared smoothed and own recorded trait windows. Three original background measures per species. Report both actual reweighted recorded ITV and smoothed coordinate variation, retained probability, ESS, fraction of contributing record mass actually inside the strict box, recorded climate variances and geographic partitions. The geographic partition here concerns the entire restricted record measure rather than variance within each trait lattice point. Retain unsupported rows. Primary central box fixed before outcome, ESS20 support. All other windows sensitivity, no favorable selection.

Local core joint_window_core.py exact Git blob d8457930409dc90de9a8b0f9eed18876b4ed7681 matches commit e8b77666. Independent direct product kernel test: cropped density max error4.3368e-19, adjoint max error1.7764e-15; moment identities and geographic-only fixture pass. Runner272443ea, workflow4f5e4520. [Run48726552989](https://github.com/zuizui0223/azami/actions/runs/48726552989) job149785340724 launched; checkout in progress at checkpoint, empirical results not yet available. Expected2916 arm windows,14580 axis rows,1458 paired comparisons and12 full-reference replay rows. Original successful authorization/cleanup contract unchanged; stop on access refusal. No empirical claim of simultaneous trait restriction yet. No new manuscript edits.