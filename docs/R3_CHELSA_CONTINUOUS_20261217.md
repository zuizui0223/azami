# R3 continuous novelty in introduced thistles

[GitHub Actions run 49977210407](https://github.com/zuizui0223/azami/actions/runs/49977210407) completed at dd1a4a101d45a24b3799f08bf3344404459d0cc7. Aggregate-only transcript below. The analysis is exploratory. The adopted R3 hypervolumes remain unchanged.

## Interpretation

On the joint sample, CV's record-weighted rank coefficient for climate rarity shifts from −0.065 to −0.0025 after adjustment for distance, ecoregion and taxonomic bee turnover. CA shifts from −0.030 to −0.0057. Observer balancing and the alternative phylogenetic index leave small adjusted climate coefficients. The phylogenetic turnover association in CA is negative and small, and the taxonomic version is imprecise. No causal effects of pollinators, genetic change or local adaptation are identified.

## Scope and limitations

Only CHELSA 2.1 1981–2010, legacy official distribution. [Independent file audit](https://github.com/zuizui0223/azami/actions/runs/49976859242). SHA256 values below. Grid geometry agrees with the previous contract, but only the radiation file has the same SHA. Annual precipitation scale is 0.1 here. BIO rasters have no declared NoData marker. We removed 65535 and masked mean temperatures outside −95 to +65 °C. All 297622 focal records had finite values and the three-trait totals match. This cannot certify identical pixel values. No WorldClim inputs or results enter this analysis.

Native means and SDs standardize 5D climate and 3D traits separately. Gaussian negative log density (h=0.5, up to a constant) is evaluated at each introduced record. The empirical 95th percentile of leave-one-record-out native rarity defines a diagnostic tail, not a volume, a PCA core, or an independent native holdout. It flags 39266/40577 CA and 40444/44077 CV as low density in climate space. Because this is extremely asymmetric, do not interpret the fraction as novel climate occupancy. Validate archived-vs-legacy pixels, native sampling concentration and bandwidth before interpreting the tail. No membership of the historical 13 cells follows from this run.

SUPPORT gives native, introduced and joint introduced n, then bee hexagons, target ecoregions and 5° blocks. TAIL gives number of records and number of trait-tail records. Models use all introduced observations or the subset jointly covered by bee and RESOLVE layers. Standardized pooled ranks are fixed before record or equal-user weighting. Beta order is climate rarity, nearest native distance, and mean Simpson turnover relative to equally weighted occupied native bee hexagons (taxonomic or phylogenetic). Ecoregion demeaning begins with eco. se5 and seEco are separate conditional sandwich standard errors, with no propagation of native KDE uncertainty or multiplicity adjustment.

SPATIAL 3/4 denote taxonomic/phylogenetic turnover. Spatial radial bases have scales 500 and 1000 km. Penalized Gaussian location-scale models use normal scores, observer balancing and ecoregion intercepts. Entries are predicted mean difference and geometric mean conditional variance ratio from the 25th to 75th percentile of each predictor, others fixed. They measure dispersion in transformed rarity, not raw trait variance. No intervals are available for these contrasts.

## Legacy SHA256

```
bio1 f584314e12be7cd63d0e2292f4655173030e3e547ce36a2a97ecbdabc4f87a53 (20880, 43200) [0.0083333333, 0.0, -180.00013888885002, 0.0, -0.0083333333, 83.99986041515001] EPSG:4326 (0.1,) (-273.15,) None ('uint16',) None None
bio4 771b1037b33d46800608a96bd12c569755447aa0b8762a8a731fbc06a4f6125e (20880, 43200) [0.0083333333, 0.0, -180.00013888885002, 0.0, -0.0083333333, 83.99986041515001] EPSG:4326 (0.1,) (0.0,) None ('uint16',) None None
bio12 070c2309ead1ae703652e87f1ca51ba390c9ddfd9a236944528ae8b1c53a4e9a (20880, 43200) [0.0083333333, 0.0, -180.00013888885002, 0.0, -0.0083333333, 83.99986041515001] EPSG:4326 (0.1,) (0.0,) None ('uint16',) None None
bio15 1c45e31b3204be33a3005723163b9d84bda96f5152e9b1c629e6cae72ce011bd (20880, 43200) [0.0083333333, 0.0, -180.00013888885002, 0.0, -0.0083333333, 83.99986041515001] EPSG:4326 (0.1,) (0.0,) None ('uint16',) None None
rsds cc1ad14a70a1a940be3d01d918d4c3f7e35db95b86b12af9be5487e1bbc1fc7d (20880, 43200) [0.0083333333, 0.0, -180.00013888885002, 0.0, -0.0083333333, 83.99986041515001] EPSG:4326 (0.001,) (0.0,) 65535.0 ('uint16',) None None
```

## Aggregate transcript

```
R3 synthetic tests passed
SOURCE AVAILABILITY True True
LEGACY chelsa_bio01 297622 [ 1.45  9.35 17.55]
LEGACY chelsa_bio04 297622 [ 142.1  807.8 1272.4]
LEGACY chelsa_bio12 297622 [ 332.021  852.9   2132.1  ]
LEGACY chelsa_bio15 297622 [ 8.9 25.3 93.2]
LEGACY chelsa_rsds_mean 297622 [ 8.983 13.277 20.443]
legacy cohort Cirsium arvense 45875 40577
legacy cohort Cirsium vulgare 30560 44077
SUPPORT Cirsium arvense 45875 40577 39105 nativeHex 368 targetHex 215 eco 83 blocks 79
TAIL Cirsium arvense all 40577 1563
TAIL Cirsium arvense joint 39105 1509
TAIL Cirsium arvense KDE_out 39266 1518
TAIL Cirsium arvense KDE_in 1311 45
R3 Cirsium arvense all obs clim {'beta': [-0.02958], 'se5': [0.01114], 'seEco': [0.01107], 'condition': 1.0, 'residual_sd': [1.0, 1.0]}
R3 Cirsium arvense all obs dist {'beta': [-0.02981, 0.00759], 'se5': [0.01164, 0.00759], 'seEco': [0.01152, 0.00897], 'condition': 1.03, 'residual_sd': [1.0, 1.0, 1.0]}
R3 Cirsium arvense all user clim {'beta': [-0.01606], 'se5': [0.00982], 'seEco': [0.00945], 'condition': 1.0, 'residual_sd': [0.9974, 1.0056]}
R3 Cirsium arvense all user dist {'beta': [-0.0161, 0.00111], 'se5': [0.00998, 0.00893], 'seEco': [0.00957, 0.00826], 'condition': 1.04, 'residual_sd': [0.9974, 1.0056, 1.0138]}
R3 Cirsium arvense joint obs clim {'beta': [-0.03006], 'se5': [0.01157], 'seEco': [0.01151], 'condition': 1.0, 'residual_sd': [1.0, 1.0]}
R3 Cirsium arvense joint obs dist {'beta': [-0.03026, 0.00765], 'se5': [0.01206, 0.00764], 'seEco': [0.01198, 0.00907], 'condition': 1.03, 'residual_sd': [1.0, 1.0, 1.0]}
R3 Cirsium arvense joint obs eco {'beta': [-0.00641, -0.00987], 'se5': [0.00889, 0.01205], 'seEco': [0.00802, 0.01114], 'condition': 1.31, 'residual_sd': [0.9952, 0.5813, 0.4527]}
R3 Cirsium arvense joint obs tax {'beta': [-0.00571, -0.00232, -0.01386], 'se5': [0.00911, 0.01304, 0.01335], 'seEco': [0.00866, 0.01676, 0.01869], 'condition': 1.74, 'residual_sd': [0.9952, 0.5813, 0.4527, 0.5154]}
R3 Cirsium arvense joint obs phy {'beta': [-0.0016, 0.00503, -0.02117], 'se5': [0.00874, 0.01418, 0.00591], 'seEco': [0.00865, 0.01333, 0.00673], 'condition': 2.03, 'residual_sd': [0.9952, 0.5813, 0.4527, 0.7357]}
R3 Cirsium arvense joint user clim {'beta': [-0.01628], 'se5': [0.01038], 'seEco': [0.00978], 'condition': 1.0, 'residual_sd': [0.9971, 1.0051]}
R3 Cirsium arvense joint user dist {'beta': [-0.01634, 0.00149], 'se5': [0.0106, 0.00944], 'seEco': [0.00991, 0.00865], 'condition': 1.04, 'residual_sd': [0.9971, 1.0051, 1.017]}
R3 Cirsium arvense joint user eco {'beta': [-0.00048, -0.00613], 'se5': [0.00914, 0.01046], 'seEco': [0.00919, 0.00717], 'condition': 1.25, 'residual_sd': [0.9936, 0.5694, 0.4642]}
R3 Cirsium arvense joint user tax {'beta': [0.00046, 0.00143, -0.01369], 'se5': [0.0099, 0.01136, 0.01626], 'seEco': [0.00993, 0.01308, 0.02132], 'condition': 1.73, 'residual_sd': [0.9936, 0.5694, 0.4642, 0.5302]}
R3 Cirsium arvense joint user phy {'beta': [0.00758, 0.01454, -0.02936], 'se5': [0.0099, 0.01002, 0.00766], 'seEco': [0.0098, 0.00767, 0.00829], 'condition': 2.05, 'residual_sd': [0.9936, 0.5694, 0.4642, 0.7502]}
SPATIAL Cirsium arvense 3 500 {'success': True, 'knots': 90, 'iqr_mean_and_variance_ratio': {'climate': [0.02663, 1.01388], 'distance': [0.00446, 0.86358], 'bee': [-0.01582, 1.1183]}}
SPATIAL Cirsium arvense 3 1000 {'success': True, 'knots': 33, 'iqr_mean_and_variance_ratio': {'climate': [0.00677, 1.01674], 'distance': [0.01525, 0.92068], 'bee': [7e-05, 1.0992]}}
SPATIAL Cirsium arvense 4 500 {'success': True, 'knots': 90, 'iqr_mean_and_variance_ratio': {'climate': [0.02611, 1.01299], 'distance': [0.01464, 0.85183], 'bee': [-0.04081, 1.04646]}}
SPATIAL Cirsium arvense 4 1000 {'success': True, 'knots': 33, 'iqr_mean_and_variance_ratio': {'climate': [0.01771, 1.01809], 'distance': [0.01397, 0.95637], 'bee': [-0.04059, 1.04639]}}
SUPPORT Cirsium vulgare 30560 44077 41571 nativeHex 285 targetHex 309 eco 137 blocks 115
TAIL Cirsium vulgare all 44077 2393
TAIL Cirsium vulgare joint 41571 2258
TAIL Cirsium vulgare KDE_out 40444 2183
TAIL Cirsium vulgare KDE_in 3633 210
R3 Cirsium vulgare all obs clim {'beta': [-0.06304], 'se5': [0.01139], 'seEco': [0.01033], 'condition': 1.0, 'residual_sd': [1.0, 1.0]}
R3 Cirsium vulgare all obs dist {'beta': [-0.02381, -0.0747], 'se5': [0.01158, 0.01203], 'seEco': [0.01239, 0.01118], 'condition': 1.79, 'residual_sd': [1.0, 1.0, 1.0]}
R3 Cirsium vulgare all user clim {'beta': [-0.06439], 'se5': [0.00858], 'seEco': [0.00868], 'condition': 1.0, 'residual_sd': [1.0004, 1.0185]}
R3 Cirsium vulgare all user dist {'beta': [-0.02921, -0.06298], 'se5': [0.01145, 0.01319], 'seEco': [0.01274, 0.01216], 'condition': 1.93, 'residual_sd': [1.0004, 1.0185, 0.9846]}
R3 Cirsium vulgare joint obs clim {'beta': [-0.06532], 'se5': [0.01109], 'seEco': [0.00988], 'condition': 1.0, 'residual_sd': [1.0, 1.0]}
R3 Cirsium vulgare joint obs dist {'beta': [-0.02478, -0.07732], 'se5': [0.01143, 0.01115], 'seEco': [0.01209, 0.01057], 'condition': 1.79, 'residual_sd': [1.0, 1.0, 1.0]}
R3 Cirsium vulgare joint obs eco {'beta': [-0.0035, -0.06066], 'se5': [0.0097, 0.02832], 'seEco': [0.00942, 0.03269], 'condition': 2.93, 'residual_sd': [0.9912, 0.5104, 0.1747]}
R3 Cirsium vulgare joint obs tax {'beta': [-0.00249, -0.05179, -0.01368], 'se5': [0.00951, 0.03115, 0.01686], 'seEco': [0.00957, 0.03093, 0.01795], 'condition': 3.26, 'residual_sd': [0.9912, 0.5104, 0.1747, 0.3065]}
R3 Cirsium vulgare joint obs phy {'beta': [-0.00318, -0.05841, -0.0046], 'se5': [0.00962, 0.02791, 0.0107], 'seEco': [0.00957, 0.02846, 0.01398], 'condition': 3.02, 'residual_sd': [0.9912, 0.5104, 0.1747, 0.4216]}
R3 Cirsium vulgare joint user clim {'beta': [-0.06608], 'se5': [0.00841], 'seEco': [0.00837], 'condition': 1.0, 'residual_sd': [1.0003, 1.0217]}
R3 Cirsium vulgare joint user dist {'beta': [-0.03023, -0.06481], 'se5': [0.01151, 0.01274], 'seEco': [0.01258, 0.0121], 'condition': 1.93, 'residual_sd': [1.0003, 1.0217, 0.9829]}
R3 Cirsium vulgare joint user eco {'beta': [-0.00227, -0.05843], 'se5': [0.01312, 0.02831], 'seEco': [0.01295, 0.04051], 'condition': 2.74, 'residual_sd': [0.9922, 0.5021, 0.1834]}
R3 Cirsium vulgare joint user tax {'beta': [0.00062, -0.03794, -0.03126], 'se5': [0.01283, 0.03477, 0.0207], 'seEco': [0.01298, 0.03667, 0.02143], 'condition': 3.08, 'residual_sd': [0.9922, 0.5021, 0.1834, 0.3169]}
R3 Cirsium vulgare joint user phy {'beta': [-0.00133, -0.05313, -0.01005], 'se5': [0.01294, 0.02843, 0.01226], 'seEco': [0.01296, 0.03632, 0.0141], 'condition': 2.86, 'residual_sd': [0.9922, 0.5021, 0.1834, 0.4358]}
SPATIAL Cirsium vulgare 3 500 {'success': True, 'knots': 122, 'iqr_mean_and_variance_ratio': {'climate': [-0.03225, 0.99962], 'distance': [-0.03605, 1.15376], 'bee': [-0.0652, 0.89251]}}
SPATIAL Cirsium vulgare 3 1000 {'success': True, 'knots': 52, 'iqr_mean_and_variance_ratio': {'climate': [-0.02644, 1.00887], 'distance': [0.01996, 1.07119], 'bee': [-0.084, 0.93185]}}
SPATIAL Cirsium vulgare 4 500 {'success': True, 'knots': 122, 'iqr_mean_and_variance_ratio': {'climate': [-0.03128, 0.99146], 'distance': [-0.06897, 1.13475], 'bee': [-0.04434, 0.94073]}}
SPATIAL Cirsium vulgare 4 1000 {'success': True, 'knots': 52, 'iqr_mean_and_variance_ratio': {'climate': [-0.02616, 1.00366], 'distance': [-0.01499, 1.06833], 'bee': [-0.0362, 0.95353]}}
```
