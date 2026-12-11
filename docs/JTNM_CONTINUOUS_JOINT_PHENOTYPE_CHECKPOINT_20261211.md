# JTNM full continuous floral repertoire × climate — projection bounds and implementation checkpoint (2026-12-11)

Continuation of the continuous directional budget, with three continuous traits jointly rather than selecting the largest scalar contrast. S2 only, no S1/external plants, no new predictor search. Main, original estimators, Part I and manuscript unchanged.

## Completed empirical aggregate bounds
Actual original PR253 geographic archive SHA256 b4a2167948ad3d20b586f33cbc08219b24471f671d32e0c5cffa0825a7dc3a6e (16406393991), PR255 single-axis archive f047a23c01fee12c1e91465c95aa367098195091ff867b21d6874405dfd15910 (16422465791), multivariate archive ec5ff74b2b505a79d1a740aac68723d9fe9782d7278b1d5ad2e5128158eaf488 (16424801365) reopened, exact hashes and CRCs pass. All three receipts source161089. All 288 unique scalar summary rows and six exact joint phenotype marginal overlaps joined to give96 fixed empirical bounds. Data processing: at fixed common climate weights, projection to any one trait cannot increase conditional mean TV or climate-matched marginal TV. With climate overlap alpha, joint trait marginal TV D, scalar maximum conditional TV c and matched marginal TV s, joint matched marginal TV >=max(s,(D-1+alpha)/alpha,0); joint conditional mean TV >= max(c,that bound). Joint E,T TV >=max(1-alpha,D). These are deterministic lower bounds, not exact 6D joint estimates, not necessarily sharp.

|Species|Background|Climate|Joint trait marginal TV|Joint conditional mean TV lower|Joint climate-matched marginal TV lower|
|---|---|---|---:|---:|---:|
|CA|raw|PC3|.045228|.049724|.034324|
|CA|200km|PC3|.054538|.050079|.035868|
|CA|full|PC3|.052948|.048787|.035926|
|CV|raw|PC3|.062393|.094309|.078600|
|CV|200km|PC3|.069798|.095282|.076450|
|CV|full|PC3|.068747|.095334|.076822|
|CA|200km|BIO15|.054538|.037998|.035602|
|CV|200km|BIO15|.069798|.068591|.065122|

The conditional lower bounds in CV are supplied by chroma, not direct evidence of an additional multivariate interaction. Actual empirical joint excess relative to scalar projections still unknown.

## Continuous synthetic counterexample, executed
Three trait coordinates each centered at +/-1.5 and one climate coordinate similarly centered; equal weights on the four trait sign combinations whose product matches the climate sign in N and its opposite in I. Apply identical independent product Gaussian kernels h=.5, step=.25, four-sigma truncated on a padded lattice. This synthetic construction has the same entire pooled three-trait distribution, climate distribution, and every one-/two-trait-by-climate projection in both arms. Numerical checks: all six one-/two-trait-by-climate projection TV <=5.142e-17, full trait marginal TV8.619e-18, climate marginal TV5.552e-17, actual full joint E,T TV .9871721978787698; mean conditional TV .9871721978787695 and cancellation fraction1. This is an illustration of mathematical identifiability, not an empirical estimate or a realistic generative claim. Executed local validate_three_trait_coupling.py SHA256 b375a818d56c9532d485f16000b57bf1f6f266367c146186feb0cafce6b3a5a2; output synthetic_joint_pairing.csv. projection_bounds.csv SHA256 f30c9512c08c3d43fe331152ef20f87fe5307d5177546d061de95febaa8168dc. Both provided locally.

## New empirical implementation
Frozen [design](https://github.com/zuizui0223/azami/blob/565914c576487b7e2bf95d4a68c7cca6a8eb90a8/analysis/v5/JTNM_CONTINUOUS_JOINT_PHENOTYPE_DESIGN_20261211.md), [implementation](https://github.com/zuizui0223/azami/blob/90c0936afcb377eff6d967efde40f9246a0200a5/analysis/v5/jtnm_continuous_joint_phenotype.py), workflow ee62a611. Existing authorized PR255 source gate/cleanup unchanged. 12 conditions: 2 taxa × 3 original record measures × (BIO15,PC3). Exact 4D streamed integration for BIO15; PC3 6D fixed 32768 mixture draws with exact lattice mass point evaluation, both conditional directional budgets. Marginals, pooled conditional subprobabilities, signed alignment G and X are computed exactly in both directions. 6D TV and C integrals estimated by fixed numerical integration, simultaneous Hoeffding halfwidth sqrt(log(720)/(65536)) ~.01002 mass units; not biological uncertainty. Exact scalar moment, TV and joint phenotype overlap replays required. No empirical joint grids/records exported.

[Run48701603034](https://github.com/zuizui0223/azami/actions/runs/48701603034), job149702302147: dependencies and source-free exact dense-vs-slice/adjoint/6D point density/numerical integral tests completed successfully; authorized source restoration in progress at checkpoint. Empirical 4D/6D output not yet verified. Do not claim actual extra joint association, adaptation or independent biological replication. No additional model search. Preserve support limitations, source ancestry and stage/colour validity limitations.
