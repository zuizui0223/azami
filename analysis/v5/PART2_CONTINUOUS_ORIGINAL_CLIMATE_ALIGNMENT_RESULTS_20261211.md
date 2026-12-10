# Continuous original climate alignment — empirical completion (2026-12-11 JST)

Author continuation: distinguish mean climate breadth change from the signed density–breadth association in continuous measured floral traits. Existing PR255 source authorization unchanged; workflow a997fd80, implementation e4f22fa1, design 3aa65fd7. Run [48574281312](https://github.com/zuizui0223/azami/actions/runs/48574281312), job149250452341 SUCCESS including both synthetic validations, original source restoration, PR253/D1 replay, continuous geographic benchmark replay, private cleanup and aggregate inventory. Actual continuous archive16420715537 downloaded and opened; SHA256 871c87a6601f1ec02fabc24f4f1d7cb788c1b663a20c3515b13f3d7d8c492375, all five CRCs pass; COMPLETE161089 records,648 summaries,25452 supported curve rows,4392 signed attribution rows,72 latent replay rows. Original continuous aggregate16406393991 SHA256 b4a2167948ad3d20b586f33cbc08219b24471f671d32e0c5cffa0825a7dc3a6e also reopened, CRC pass. Independent local audit: unique keys, all707 scalar coordinates in the 18 retained settings match previous density/ESS support, curve and summary nesting errors <=2.67e-15, recalculated supported covariance errors <=1.13e-16 and correlation errors <=2.20e-14, signed recorded mean decomposition <=1.23e-14 and recorded/latent covariance decomposition <=4.05e-16. ESS absolute differences <=2.32e-9 on replay (floating point). Derived 216 metric and1440 variable-attribution rows locally. No additional raw fit or independent biological replication.

## Main distinction (CV chroma)

All variables use original species-native standardization and continuous trait h=.5/.25 quadrature, equal records before optional original PC3-based common-availability adjustment. Covariances and correlations of smooth functions across the same ESS>=20 displayed trait support, weighted by common trait density; means integrate all common mass. No p-values or confidence intervals. Note the label PC3_trace denotes sum of three retained whitened PC variances, not the single third PC. Original five-coordinate trace differs from that trace.

|Original climate variable|Mean variance change, 200km|Density-loss mean minus density-gain mean variance change|Relative density/variance Pearson r: raw / 200km / full WCVP|
|---|---:|---:|---|
|BIO12 annual precipitation|-.387211|+.358528|-.950943 / -.813165 / -.831808|
|BIO1 annual mean temperature|-.364840|+.059079|-.284397 / -.496636 / -.339458|
|BIO4 temperature seasonality|+.393137|+.069146|+.875911 / -.690987 / -.491101|
|BIO15 precipitation seasonality|+4.973971|+.359998|-.698727 / -.889923 / -.835738|
|RSDS mean radiation|-.002201|+.113934|-.856764 / -.814979 / -.888711|

Original five-axis trace common-weighted change +4.612856 (loss +4.969977, gain +4.009292). BIO15 accounts for most average increase, with other variables net negative. BIO12 mean variance decreases, but less in density-loss trait neighborhoods. Both precipitation variables contribute to the difference between density-loss and density-gain neighborhoods.

Exact signed decomposition of the observed-coordinate projected PC1–3 trace covariance with relative density contrast: 200km total -.0229515195861; BIO12 diagonal -.012270 (53.4624%), BIO15 diagonal -.006198 (27.0066%), radiation diagonal 7.2062%, BIO1 diagonal 2.9006%, BIO4 diagonal 2.5444%, signed cross-variable sum 6.8798%. Raw BIO12 diagonal68.7731%, BIO15 14.0887%; full WCVP50.6924%,27.3673%. Distinguish from original five-axis trace covariance (200km -.038437456, BIO15 -.015796 and BIO12 -.013496) and from latent PC3 trace covariance -.022782566535 (recorded-to-latent measure residual +.000168953051; not biological component). Signed terms can offset; no causal explanation share. In the recorded PC basis PC2 mean variance change +1.940413 versus PC3 -.376357 and PC1 -.414238 (200km). PC3 nevertheless supplies the largest negative covariance term -.016392, PC2 -.007539, PC1 +.000980. Expansion and differentiation of expansion along trait coordinate are distinct.

## Robustness to climate metric

Relative density/conditional variance change correlations for CV chroma:
|Climate measure|Raw|200km|Full WCVP|
|---|---:|---:|---:|
|Original five standardized axes, recorded trace|-.955044|-.956420|-.951213|
|Recorded whitened PC1–3 trace|-.967198|-.934520|-.953867|
|Original latent PC1–3 trace|-.967198|-.929222|-.953579|

Absolute density contrast correlations for original five-axis trace -.944518/-.953623/-.953915. Thus strong negative association does not require retained PCs or latent smoothing. CA original-five chroma relative correlations -.030410/-.287381/-.279023 and absolute -.028550/+.012473/+.068372, no corresponding strong robust relationship. CV angle original-five relative -.038758/-.690734/-.676475, outline -.079781/-.253804/-.222341; preserve climate/trait specificity.

Biological interpretation: observed occupied precipitation-seasonality dispersion increases broadly, while variation in conditional climate breadth along the chroma density redistribution is also associated with annual precipitation dispersion. Strong signed alignment is not evidence that mean annual precipitation decreases, that dry climates select a particular chroma, or that climate explains the frequency shift. The variables are correlated, the attribution is algebraic and metric-dependent, background adjustment is derived in PC3 (not exact five-variable matching), observed trait values are photographs and current ranges are not historical ancestors. Unresolved source composition and observation bias remain. No universal law across species or trait axes.

No Part I, original estimators, manuscript or main changes. Retain previous negative findings. Next distinct question: estimate signed conditional mean/distribution of BIO12 and BIO15 at the same continuous chroma coordinate and separate climate distribution reweighting from conditional trait frequency change; don't infer mean directions from dispersion. Before new fits check the already completed native conditional transport and original V14.3 signed results, to avoid repeating prior tests.
