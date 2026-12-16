# Does climatic rarity track shifts in location, spread or trait combinations?

[Verified aggregate run](https://github.com/zuizui0223/azami/actions/runs/49933371358), commit 23b7b388d11861c4474b1d97262c97a162e99d02. Artifact 17059239641 SHA256 38ad204e12f2c8104b2a55d0e5040606d8949e263e90f7594d913afce5d3301f. These exploratory follow-ups reuse the original 32 reference draws, 1° medians and 20° blocks. Neither species was used as a statistical control for the other.

## Continuous climate rarity

For each native reference draw we evaluated negative log density with the original h = 0.5 kernel and summed the three marginal negative log densities under independence. Their difference is a log density ratio. We averaged scores over draws and used the original region-centred rank calculation. In CV, joint ρ = .15129, independent ρ = .14712, difference .00417 (Holm .241). CA .06158 and .06434. The original joint association is largely retained when accounting only for marginal rarity. The difference of correlations is a descriptive effect size, with the score sign-flip comparison conditional on observed normalizations.

On the unranked response scale the slopes against fractional climate rarity rank add exactly. CV 1.402 = 1.152 marginal + .250 dependence (17.8% of the total slope). The latter was positive (Holm .00858), indicating that combinations were also less typical relative to the product of native marginal densities. Its own rank association was sensitive to scale (ρ .126, Holm .204). This term is defined by the native density, including potential finite-sample behavior in the tails. It cannot establish a change in introduced covariance. The slope fraction does not partition the original ρ.

## Regional high versus low rarity

Within each region with at least six introduced cells, compare the top and bottom halves by climatic rarity, omitting the middle cell for odd counts. These groups differ from the original PCA-env exterior cohort. Weight regions by cells per half. Measure spread as the sum of three sample variances of cell medians standardized in native SD units. CV across 17 regions and 1,090 cells showed 2.062 to 3.018 (+46.4%, 12/17 positive, all leave-one-region differences positive). Regional trace test P .0142, Holm .142. Equal-region contrast +.771, P .063. Mean-vector and covariance contrasts had P .468 and .845. CA across 12 regions and 842 cells showed 1.626 to 2.051 (+26.2%, P .195, Holm 1). This is between-cell spread. Variation among individuals within populations and selection are unresolved.

Each family uses two-sided whole-region sign randomization under symmetry (exact through 16 blocks, otherwise 99,999 random maps plus observed). Vector tests use squared length. Holm corrections across both species are separate for 10 omnibus tests, 26 components and 26 rarity diagnostics. Sensitivity specifications have their own adjustments. The earlier two-test primary Gaussian result retains its original family. No new species interaction is tested.

Scales for geographic linkage come from the original standard R pilot, artifact 15248972769, SHA256 0966054331a64d90c85ba92ce7dc3fa6b226c7939e2a1638f5be9405beddaddd. Original private observations stay in the runner.
