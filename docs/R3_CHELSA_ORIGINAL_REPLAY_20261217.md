# R3 | Original CHELSA v2.1 replay, 1981–2010

[Run 49987030520](https://github.com/zuizui0223/azami/actions/runs/49987030520) succeeded at [4c75828](https://github.com/zuizui0223/azami/blob/4c75828d136188b5e6a7f6aec699c1aa66909c91/analysis/v5/r3_sensitivity.py). Use this run for the continuous sensitivity. It supersedes the legacy climate sensitivity (49977210407) and does not replace the adopted R3 geometry. No WorldClim input entered this fit.

## Provenance and checks

The four bioclimatic variables came from the current CHELSA download location https://zhc-c.s3.cloud.switch.ch/chelsa02/chelsa/global/bioclim/ under each variable's 1981–2010 directory. The radiation raster came from the original chelsav2 archive. All five SHA256 strings below were compared to [the existing source contract](../analysis/v4/environment_source_metadata.json) in the runner and again against the logged hashes. The reader checks grid, affine, dtype, nodata, scale and offset. All 297,622 wild observations and 85,414 background points had values on all five axes. The 144,178-record deduplicated reference and original PCA-env checks passed. Both public context layers passed. The trait-complete roster was 161,089 records.

## Two distinct definitions

Using the original background-adjusted PCA-env annual climate 95% core, the number of introduced observations outside the core is 10,182 in C. arvense and 13,536 in C. vulgare. Within this classification the **trait tail** is a new record-level diagnostic. It flags joint trait negative log density above the native 95th percentile using leave-one-record-out native calibration, Gaussian bandwidth 0.5 on native-standardized axes. It does not label a novel genotype, nor does it reproduce the 13 historical geographic cells or quantify hypervolume.

| Species | Inside climate core, trait tail | Outside climate core, trait tail | Climate unclassified |
|---|---:|---:|---:|
| C. arvense | 1180/30390 (3.88%) | 383/10182 (3.76%) | 5 |
| C. vulgare | 1785/30540 (5.84%) | 608/13536 (4.49%) | 1 |

These are descriptive frequencies. A separate five-dimensional record-density climate threshold flags 39,265/40,577 and 40,445/44,077. The extreme asymmetry persists with the exact files. That threshold should not be interpreted as PCA-env core exit. The available evidence does not separate effects of dimension, background, bandwidth or clustered recording effort.

## Conditional results

Among introduced records with both ecoregion and potential bee assemblage coverage, n = 39,105 and 41,571. With equal record weight, standardized climate rank coefficients were −0.03005 and −0.06532 before adjustment, then −0.00570 and −0.00250 with nearest native distance, ecoregion and taxonomic turnover. The latter 5° block sandwich SEs are 0.00911 and 0.00951. Equal observer weighting gives +0.00047 and +0.00061. There is little evidence for a common positive association within ecoregions. No causal attribution is implied.

The beta arrays list climate, distance and bee turnover in that order where applicable. Bee turnover is mean Simpson dissimilarity to equally weighted native occupied hexagons, using species (tax, 3) or branch lengths (phy, 4). The source is potential regional fauna, not observed visits. Rank scaling precedes observation or equal-observer weighting. The eco, tax and phy models demean within ecoregions. Cluster SEs use 5° blocks or ecoregions and condition on the native reference. No multiplicity correction. SPATIAL reports normal-score mean shifts and conditional variance ratios from predictor quartile 1 to 3 for observer-balanced penalized location-scale models at two radial scales (500/1000 km). These variance ratios concern transformed rarity, not raw chroma. They have no fitted uncertainty intervals.

## Aggregate output

VERIFIED fields are SHA256, valid focal records and valid background points. CORE tuples are climate label (0 inside, 1 outside, −1 unclassified), count and trait-tail count.

```
R3 synthetic tests passed
SOURCE AVAILABILITY True True
VERIFIED chelsa_bio01 5b2c7b9fcaa2dfaf1b49a4f943e779b9b0b9ebb35b21824b48b1c2ce1e8e629a 297622 85414
VERIFIED chelsa_bio04 8e877c21b65a17a265982295c4f3ea3419d9753d22380a3520c33474ed4cddd2 297622 85414
VERIFIED chelsa_bio12 918441cac0b633227d2a6dcc0ddcfb5efd40e015a426951a01cfbf9ba2f7a22c 297622 85414
VERIFIED chelsa_bio15 0f349681b70c3502fd8027da5d266d0bf1d1e4ffd64d20fa4c1e8247f5a6b328 297622 85414
VERIFIED chelsa_rsds_mean cc1ad14a70a1a940be3d01d918d4c3f7e35db95b86b12af9be5487e1bbc1fc7d 297622 85414
ROSTER Cirsium arvense 45875 40577 10182
ROSTER Cirsium vulgare 30560 44077 13536
CORE Cirsium arvense [(0, 30390, 1180), (1, 10182, 383), (-1, 5, 0)]
SCORES Cirsium arvense climate 7.036710996574968 [ 7.26608711  9.03354969 14.01534807] trait 5.84145032813287 [2.06316522 2.81533018 5.53107063]
SUPPORT Cirsium arvense 45875 40577 39105 nativeHex 368 targetHex 215 eco 83 blocks 79
TAIL Cirsium arvense all 40577 1563
TAIL Cirsium arvense joint 39105 1509
TAIL Cirsium arvense KDE_out 39265 1518
TAIL Cirsium arvense KDE_in 1312 45
R3 Cirsium arvense all obs clim {'beta': [-0.02958], 'se5': [0.01114], 'seEco': [0.01107], 'condition': 1.0, 'residual_sd': [1.0, 1.0]}
R3 Cirsium arvense all obs dist {'beta': [-0.02981, 0.00759], 'se5': [0.01164, 0.00759], 'seEco': [0.01152, 0.00897], 'condition': 1.03, 'residual_sd': [1.0, 1.0, 1.0]}
R3 Cirsium arvense all user clim {'beta': [-0.01605], 'se5': [0.00982], 'seEco': [0.00945], 'condition': 1.0, 'residual_sd': [0.9974, 1.0056]}
R3 Cirsium arvense all user dist {'beta': [-0.01609, 0.00111], 'se5': [0.00998, 0.00893], 'seEco': [0.00958, 0.00826], 'condition': 1.04, 'residual_sd': [0.9974, 1.0056, 1.0138]}
R3 Cirsium arvense joint obs clim {'beta': [-0.03005], 'se5': [0.01157], 'seEco': [0.0115], 'condition': 1.0, 'residual_sd': [1.0, 1.0]}
R3 Cirsium arvense joint obs dist {'beta': [-0.03026, 0.00765], 'se5': [0.01206, 0.00764], 'seEco': [0.01198, 0.00907], 'condition': 1.03, 'residual_sd': [1.0, 1.0, 1.0]}
R3 Cirsium arvense joint obs eco {'beta': [-0.0064, -0.00987], 'se5': [0.00889, 0.01205], 'seEco': [0.00802, 0.01114], 'condition': 1.31, 'residual_sd': [0.9952, 0.5813, 0.4527]}
R3 Cirsium arvense joint obs tax {'beta': [-0.0057, -0.00232, -0.01386], 'se5': [0.00911, 0.01304, 0.01335], 'seEco': [0.00866, 0.01676, 0.01869], 'condition': 1.74, 'residual_sd': [0.9952, 0.5813, 0.4527, 0.5154]}
R3 Cirsium arvense joint obs phy {'beta': [-0.00159, 0.00504, -0.02117], 'se5': [0.00875, 0.01418, 0.00591], 'seEco': [0.00865, 0.01333, 0.00673], 'condition': 2.03, 'residual_sd': [0.9952, 0.5813, 0.4527, 0.7357]}
R3 Cirsium arvense joint user clim {'beta': [-0.01628], 'se5': [0.01038], 'seEco': [0.00978], 'condition': 1.0, 'residual_sd': [0.9971, 1.0051]}
R3 Cirsium arvense joint user dist {'beta': [-0.01633, 0.00149], 'se5': [0.0106, 0.00944], 'seEco': [0.00991, 0.00865], 'condition': 1.04, 'residual_sd': [0.9971, 1.0051, 1.017]}
R3 Cirsium arvense joint user eco {'beta': [-0.00047, -0.00613], 'se5': [0.00915, 0.01046], 'seEco': [0.00919, 0.00717], 'condition': 1.25, 'residual_sd': [0.9936, 0.5694, 0.4642]}
R3 Cirsium arvense joint user tax {'beta': [0.00047, 0.00143, -0.01369], 'se5': [0.00991, 0.01136, 0.01626], 'seEco': [0.00992, 0.01309, 0.02132], 'condition': 1.73, 'residual_sd': [0.9936, 0.5694, 0.4642, 0.5302]}
R3 Cirsium arvense joint user phy {'beta': [0.0076, 0.01455, -0.02937], 'se5': [0.00991, 0.01002, 0.00766], 'seEco': [0.0098, 0.00767, 0.00829], 'condition': 2.05, 'residual_sd': [0.9936, 0.5694, 0.4642, 0.7502]}
SPATIAL Cirsium arvense 3 500 {'success': True, 'knots': 90, 'iqr_mean_and_variance_ratio': {'climate': [0.02676, 1.01402], 'distance': [0.00446, 0.86371], 'bee': [-0.01581, 1.11821]}}
SPATIAL Cirsium arvense 3 1000 {'success': True, 'knots': 33, 'iqr_mean_and_variance_ratio': {'climate': [0.00686, 1.01688], 'distance': [0.01537, 0.92064], 'bee': [5e-05, 1.09922]}}
SPATIAL Cirsium arvense 4 500 {'success': True, 'knots': 90, 'iqr_mean_and_variance_ratio': {'climate': [0.02622, 1.01307], 'distance': [0.01472, 0.85173], 'bee': [-0.04083, 1.04647]}}
SPATIAL Cirsium arvense 4 1000 {'success': True, 'knots': 33, 'iqr_mean_and_variance_ratio': {'climate': [0.0178, 1.0182], 'distance': [0.01404, 0.95639], 'bee': [-0.04061, 1.04635]}}
CORE Cirsium vulgare [(0, 30540, 1785), (1, 13536, 608), (-1, 1, 0)]
SCORES Cirsium vulgare climate 7.125913006413109 [ 6.8205654   9.3901071  17.46870668] trait 5.549170762405744 [2.27856445 3.13832659 5.64088517]
SUPPORT Cirsium vulgare 30560 44077 41571 nativeHex 285 targetHex 309 eco 137 blocks 115
TAIL Cirsium vulgare all 44077 2393
TAIL Cirsium vulgare joint 41571 2258
TAIL Cirsium vulgare KDE_out 40445 2182
TAIL Cirsium vulgare KDE_in 3632 211
R3 Cirsium vulgare all obs clim {'beta': [-0.06304], 'se5': [0.01139], 'seEco': [0.01033], 'condition': 1.0, 'residual_sd': [1.0, 1.0]}
R3 Cirsium vulgare all obs dist {'beta': [-0.02381, -0.07469], 'se5': [0.01158, 0.01203], 'seEco': [0.01239, 0.01118], 'condition': 1.79, 'residual_sd': [1.0, 1.0, 1.0]}
R3 Cirsium vulgare all user clim {'beta': [-0.06439], 'se5': [0.00858], 'seEco': [0.00868], 'condition': 1.0, 'residual_sd': [1.0004, 1.0185]}
R3 Cirsium vulgare all user dist {'beta': [-0.02922, -0.06297], 'se5': [0.01145, 0.01319], 'seEco': [0.01274, 0.01216], 'condition': 1.93, 'residual_sd': [1.0004, 1.0185, 0.9846]}
R3 Cirsium vulgare joint obs clim {'beta': [-0.06532], 'se5': [0.01109], 'seEco': [0.00988], 'condition': 1.0, 'residual_sd': [1.0, 1.0]}
R3 Cirsium vulgare joint obs dist {'beta': [-0.02478, -0.07732], 'se5': [0.01143, 0.01115], 'seEco': [0.01209, 0.01057], 'condition': 1.79, 'residual_sd': [1.0, 1.0, 1.0]}
R3 Cirsium vulgare joint obs eco {'beta': [-0.00352, -0.06067], 'se5': [0.00969, 0.02831], 'seEco': [0.00941, 0.03269], 'condition': 2.93, 'residual_sd': [0.9912, 0.5104, 0.1747]}
R3 Cirsium vulgare joint obs tax {'beta': [-0.0025, -0.05179, -0.01368], 'se5': [0.00951, 0.03115, 0.01686], 'seEco': [0.00957, 0.03093, 0.01795], 'condition': 3.26, 'residual_sd': [0.9912, 0.5104, 0.1747, 0.3065]}
R3 Cirsium vulgare joint obs phy {'beta': [-0.0032, -0.05841, -0.0046], 'se5': [0.00962, 0.02791, 0.0107], 'seEco': [0.00957, 0.02846, 0.01398], 'condition': 3.02, 'residual_sd': [0.9912, 0.5104, 0.1747, 0.4216]}
R3 Cirsium vulgare joint user clim {'beta': [-0.06608], 'se5': [0.00841], 'seEco': [0.00837], 'condition': 1.0, 'residual_sd': [1.0003, 1.0217]}
R3 Cirsium vulgare joint user dist {'beta': [-0.03023, -0.06481], 'se5': [0.01151, 0.01273], 'seEco': [0.01258, 0.0121], 'condition': 1.93, 'residual_sd': [1.0003, 1.0217, 0.9829]}
R3 Cirsium vulgare joint user eco {'beta': [-0.00228, -0.05843], 'se5': [0.01312, 0.02831], 'seEco': [0.01294, 0.04051], 'condition': 2.74, 'residual_sd': [0.9922, 0.5021, 0.1834]}
R3 Cirsium vulgare joint user tax {'beta': [0.00061, -0.03795, -0.03126], 'se5': [0.01283, 0.03477, 0.0207], 'seEco': [0.01297, 0.03667, 0.02143], 'condition': 3.08, 'residual_sd': [0.9922, 0.5021, 0.1834, 0.3169]}
R3 Cirsium vulgare joint user phy {'beta': [-0.00134, -0.05313, -0.01005], 'se5': [0.01294, 0.02843, 0.01226], 'seEco': [0.01296, 0.03632, 0.0141], 'condition': 2.86, 'residual_sd': [0.9922, 0.5021, 0.1834, 0.4358]}
SPATIAL Cirsium vulgare 3 500 {'success': True, 'knots': 122, 'iqr_mean_and_variance_ratio': {'climate': [-0.03232, 0.99954], 'distance': [-0.03461, 1.15207], 'bee': [-0.06533, 0.8926]}}
SPATIAL Cirsium vulgare 3 1000 {'success': True, 'knots': 52, 'iqr_mean_and_variance_ratio': {'climate': [-0.02646, 1.0088], 'distance': [0.02026, 1.07142], 'bee': [-0.08404, 0.93193]}}
SPATIAL Cirsium vulgare 4 500 {'success': True, 'knots': 122, 'iqr_mean_and_variance_ratio': {'climate': [-0.03129, 0.99138], 'distance': [-0.06897, 1.13521], 'bee': [-0.04437, 0.94078]}}
SPATIAL Cirsium vulgare 4 1000 {'success': True, 'knots': 52, 'iqr_mean_and_variance_ratio': {'climate': [-0.0262, 1.00359], 'distance': [-0.01463, 1.06873], 'bee': [-0.03629, 0.95362]}}
```
