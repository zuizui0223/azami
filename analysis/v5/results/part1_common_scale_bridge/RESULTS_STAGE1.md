# Common-scale bridge stage 1 — verified 2026-12-07

[Run 47847066492](https://github.com/zuizui0223/azami/actions/runs/47847066492), job 146725546922, commit 7f437d2c617f5ba566034a2f4d8daac4670387e1: success; four synthetic tests, exact historical receipt and cleartext SHA256, nested and distance identities, aggregate upload. Artifact 16073010187, 22389 bytes, API/log digest sha256:af8a321895e2d1edb1bca3b81c16446d0c41bfd5477dfc5d3c1d86de6750e740; ZIP bytes not independently hashed here. The following are log-rounded extracts, not full artifact precision. All 96 distance and 180 primary signed tests retained in the artifact; only joint and two focal relations printed. Earlier failed synthetic axis slice was fixed without changing the estimand.

## Fixed common cohort
31 taxa, 132998 original observations; 6387/814 taxon-cells at 1°/5°, same observations/scale. Density100 weight: nested joint trace components 48.9484% within 1°, 25.9529% among 1° within 5°, 13.6399% among 5° within taxon, 11.4587% among taxa. Photo-equal within taxon sensitivity 74.3815/9.9314/3.3834/12.3037%; shares use each weighting's total variance on the same global scale. Within taxon total remains 88.54%/87.70%, but local versus regional partition is weighting-sensitive. 1° 1439 singleton cells carry 26.21% density-weighted mass (4.07% equal-photo); 5° 90 singletons carry 4.04% (0.48% equal-photo). Measurement error, sampling of cells, plasticity and population variation not separated.

## Distance components (joint; identical pairs)
Within taxon 5° partial climate-distance slope: center +.606364 [+.211675,+1.156603], spread −.588200 [−.969995,−.346590], expected photo +.018164 [−.454840,+.507608]. Holm96 1/.19/1. 1° geographic-distance center +.271338, spread −.220842, expected +.050497, all Holm 1. Exact slope additivity verified on every bootstrap draw. These are pair-centered slopes on expected squared distances, not legacy standardized unsquared distances, and do not establish a causal reduction of variance. Sparse cells could create the offset: plug-in empirical within-cell variance is zero in singleton cells and mean distances are noisy. No joint reported distance coefficient passes Holm96. Do not declare a supported compensation mechanism.

## Signed coefficients
BIO15→chroma local/regional: 1° +.03750/+.12532, 5° +.06819/+.14619; regional-minus-local +.08782 [−.09374,+.25864] / +.07800 [−.04071,+.19729]. BIO12→angle local/regional: 1° −.01594/+.01413, 5° −.03279/+.03401; among-taxa +.26063 [+.10640,+.50598]. Direct among-taxon minus regional contrasts +.24650/+ .22662 with positive pointwise intervals but Holm180=1. All focal signed tests fail Holm. Bootstrap 1999 creates a minimum P=.0005 and hence minimum first Holm180=.09: no rejection possible in that family at .05 even in principle. Retain historical results; next robustness run increases resolution by fixed design, not selective resampling of positives. Neither cross-sectional association nor camera-frame measurements establishes adaptation.

## Next
Test sparse-cell support on a fixed paired cohort, same scales, density vs photo equal, sampling-error diagnostic, angle+chroma without outline, and spatial deletion. Keep old results and all nulls. No manuscript/Part II changes.

## Log extracts

### Covariance
```csv
weight,grain,level,metric,estimate,lo,hi,p,valid
density100,nested,within_1,trace_share,0.48948415,0.4426925941,0.5403763611,,1999
density100,nested,among_1_within_5,trace_share,0.2595293148,0.2373705219,0.282510512,,1999
density100,nested,among_5_within_taxon,trace_share,0.1363993964,0.112567015,0.1638172219,,1999
density100,nested,among_taxa,trace_share,0.1145871388,0.08272591223,0.1414173483,,1999
density100,nested,total,trace_share,1,1,1,,1999
density100,1,local,trace_share,0.48948415,0.4426925941,0.5403763611,,1999
density100,1,regional,trace_share,0.3959287112,0.3606977372,0.4310178335,,1999
density100,1,within_taxon,trace_share,0.8854128612,0.8585826517,0.9172740878,,1999
density100,1,among_taxa,trace_share,0.1145871388,0.08272591223,0.1414173483,,1999
density100,1,total,trace_share,1,1,1,,1999
density100,5,local,trace_share,0.7490134648,0.7055543139,0.794836239,,1999
density100,5,regional,trace_share,0.1363993964,0.112567015,0.1638172219,,1999
density100,5,within_taxon,trace_share,0.8854128612,0.8585826517,0.9172740878,,1999
density100,5,among_taxa,trace_share,0.1145871388,0.08272591223,0.1414173483,,1999
density100,5,total,trace_share,1,1,1,,1999
photo_equal,nested,within_1,trace_share,0.743815032,0.7034020776,0.7933337521,,1999
photo_equal,nested,among_1_within_5,trace_share,0.09931386217,0.07810941888,0.1206067654,,1999
photo_equal,nested,among_5_within_taxon,trace_share,0.0338340118,0.02424186923,0.04524809693,,1999
photo_equal,nested,among_taxa,trace_share,0.123037094,0.08883092559,0.1509752414,,1999
photo_equal,nested,total,trace_share,1,1,1,,1999
photo_equal,1,local,trace_share,0.743815032,0.7034020776,0.7933337521,,1999
photo_equal,1,regional,trace_share,0.133147874,0.1035422038,0.1640972347,,1999
photo_equal,1,within_taxon,trace_share,0.876962906,0.8490247586,0.9111690744,,1999
photo_equal,1,among_taxa,trace_share,0.123037094,0.08883092559,0.1509752414,,1999
photo_equal,1,total,trace_share,1,1,1,,1999
photo_equal,5,local,trace_share,0.8431288942,0.8130948585,0.880523649,,1999
photo_equal,5,regional,trace_share,0.0338340118,0.02424186923,0.04524809693,,1999
photo_equal,5,within_taxon,trace_share,0.876962906,0.8490247586,0.9111690744,,1999
photo_equal,5,among_taxa,trace_share,0.123037094,0.08883092559,0.1509752414,,1999
photo_equal,5,total,trace_share,1,1,1,,1999
```

### Signed
```csv
weight,grain,level,axis,trait,estimate,lo,hi,p,valid,holm_p
density100,1,local,annual_rain,angle,-0.0159375494,-0.1128694566,0.07271135909,0.7085,1999,1
density100,1,local,precipitation_seasonality,chroma,0.03750296188,-0.1238551317,0.1979733613,0.65,1999,1
density100,1,regional,annual_rain,angle,0.01412687759,-0.01240489314,0.05733173679,0.373,1999,1
density100,1,regional,precipitation_seasonality,chroma,0.1253216604,0.04392993376,0.196637205,0.0015,1999,0.2685
density100,1,within_taxon,annual_rain,angle,0.01323918622,-0.01378157824,0.05759026679,0.41,1999,1
density100,1,within_taxon,precipitation_seasonality,chroma,0.1250682909,0.04347402361,0.1966038709,0.0015,1999,0.2685
density100,1,among_taxa,annual_rain,angle,0.2606311825,0.1063959203,0.505982042,0.024,1999,1
density100,1,among_taxa,precipitation_seasonality,chroma,-0.06710089668,-0.3311264195,0.1889458056,0.5255,1999,1
density100,1,regional_minus_local,annual_rain,angle,0.03006442699,-0.04041641136,0.1351012811,0.47,1999,1
density100,1,regional_minus_local,precipitation_seasonality,chroma,0.08781869854,-0.09374283409,0.2586447234,0.328,1999,1
density100,1,among_taxa_minus_regional,annual_rain,angle,0.2465043049,0.08404078903,0.4849227098,0.027,1999,1
density100,1,among_taxa_minus_regional,precipitation_seasonality,chroma,-0.1924225571,-0.4618048164,0.07449615614,0.134,1999,1
density100,5,local,annual_rain,angle,-0.03279456098,-0.1125329517,0.0481795888,0.4315,1999,1
density100,5,local,precipitation_seasonality,chroma,0.06819094803,-0.03398051049,0.1519234116,0.146,1999,1
density100,5,regional,annual_rain,angle,0.03401196559,-0.0138297122,0.09146462147,0.1895,1999,1
density100,5,regional,precipitation_seasonality,chroma,0.1461926856,0.05564022274,0.227844727,0.001,1999,0.18
density100,5,within_taxon,annual_rain,angle,0.01323918622,-0.01378157824,0.05759026679,0.41,1999,1
density100,5,within_taxon,precipitation_seasonality,chroma,0.1250682909,0.04347402361,0.1966038709,0.0015,1999,0.2685
density100,5,among_taxa,annual_rain,angle,0.2606311825,0.1063959203,0.505982042,0.024,1999,1
density100,5,among_taxa,precipitation_seasonality,chroma,-0.06710089668,-0.3311264195,0.1889458056,0.5255,1999,1
density100,5,regional_minus_local,annual_rain,angle,0.06680652657,-0.04110098203,0.177165195,0.2455,1999,1
density100,5,regional_minus_local,precipitation_seasonality,chroma,0.07800173752,-0.04071254479,0.1972943947,0.2015,1999,1
density100,5,among_taxa_minus_regional,annual_rain,angle,0.2266192169,0.06114525838,0.4760966393,0.04,1999,1
density100,5,among_taxa_minus_regional,precipitation_seasonality,chroma,-0.2132935822,-0.4906565929,0.06859359544,0.111,1999,1
```

### Distance
```csv
grain,level,predictor,component,trait,taxa,groups,cell_pairs,estimate,lo,hi,p,valid,holm_p
1,within_taxon,climate_rms,center,joint,31,31,2299083,0.2648231105,-0.1880656516,0.8039598448,0.2855,1999,1
1,within_taxon,climate_rms,spread,joint,31,31,2299083,-0.2765342858,-0.58208187,-0.0198262343,0.0625,1999,1
1,within_taxon,climate_rms,expected_photo,joint,31,31,2299083,-0.01171117532,-0.3785063044,0.379062935,0.9485,1999,1
1,within_taxon,log_geographic_distance,center,joint,31,31,2299083,0.2713381451,0.05686398183,0.4844287652,0.0155,1999,1
1,within_taxon,log_geographic_distance,spread,joint,31,31,2299083,-0.2208416275,-0.4157388204,-0.04147621875,0.0215,1999,1
1,within_taxon,log_geographic_distance,expected_photo,joint,31,31,2299083,0.05049651767,-0.1360473868,0.2274543337,0.5785,1999,1
1,between_taxon_pair,climate_rms,center,joint,31,465,18094608,0.02520180816,-0.3996710316,0.531243969,0.9105,1999,1
1,between_taxon_pair,climate_rms,spread,joint,31,465,18094608,-0.149110821,-0.4649082562,0.1634039011,0.3555,1999,1
1,between_taxon_pair,climate_rms,expected_photo,joint,31,465,18094608,-0.1239090128,-0.5319789225,0.2690061827,0.567,1999,1
1,between_taxon_pair,log_geographic_distance,center,joint,31,465,18094608,0.1882734885,-0.09701299344,0.4489742365,0.188,1999,1
1,between_taxon_pair,log_geographic_distance,spread,joint,31,465,18094608,-0.1582508603,-0.3464597274,0.08152634123,0.147,1999,1
1,between_taxon_pair,log_geographic_distance,expected_photo,joint,31,465,18094608,0.03002262818,-0.2011114122,0.3372469613,0.8385,1999,1
5,within_taxon,climate_rms,center,joint,31,31,27381,0.6063642016,0.2116751868,1.156603084,0.016,1999,1
5,within_taxon,climate_rms,spread,joint,31,31,27381,-0.5882001788,-0.9699945471,-0.3465904917,0.002,1999,0.19
5,within_taxon,climate_rms,expected_photo,joint,31,31,27381,0.01816402282,-0.4548401401,0.5076075758,0.944,1999,1
5,within_taxon,log_geographic_distance,center,joint,31,31,27381,0.173386139,-0.07376692301,0.3909478391,0.1375,1999,1
5,within_taxon,log_geographic_distance,spread,joint,31,31,27381,-0.1401340325,-0.3228244499,0.04425616458,0.1245,1999,1
5,within_taxon,log_geographic_distance,expected_photo,joint,31,31,27381,0.0332521065,-0.1696823339,0.2347511206,0.7585,1999,1
5,between_taxon_pair,climate_rms,center,joint,31,465,303510,0.118274609,-0.324686342,0.6139028839,0.642,1999,1
5,between_taxon_pair,climate_rms,spread,joint,31,465,303510,-0.2816783828,-0.5909987704,-0.01323174865,0.0625,1999,1
5,between_taxon_pair,climate_rms,expected_photo,joint,31,465,303510,-0.1634037738,-0.6849267423,0.3189231654,0.55,1999,1
5,between_taxon_pair,log_geographic_distance,center,joint,31,465,303510,0.08099892819,-0.1960606121,0.3808825524,0.576,1999,1
5,between_taxon_pair,log_geographic_distance,spread,joint,31,465,303510,-0.03344448654,-0.1767029649,0.1544933505,0.683,1999,1
5,between_taxon_pair,log_geographic_distance,expected_photo,joint,31,465,303510,0.04755444165,-0.2247478916,0.3954823762,0.7985,1999,1
```

### Coverage
```csv
weight,grain,taxa,records,cells,singletons,singleton_weight,iid_mean_noise_proxy_trace
density100,1,31,132998,6387,1439,0.2621163047,0.3753613251
density100,5,31,132998,814,90,0.040369258,0.2580619339
photo_equal,1,31,132998,6387,1439,0.04068173947,0.2234602751
photo_equal,5,31,132998,814,90,0.004770838799,0.05818516641
```

### Receipt
```json
{"status": "exploratory_stage1_common_scale_bridge", "source": {"decoded_sha256": "342d78e9a8a960e8d9bdcf0bc2cdacd13bee48214a8b962419d5a71d5aef46ed", "source_observations": 313350, "quality_eligible_matched_observations": 157822, "matched_source_taxa": 242}, "common_taxa": 31, "common_records": 132998, "original_eligible_taxa": [63, 31], "bootstrap": 1999, "common_scale_mean": {"annual_rain": 988.0725158747339, "mean_temperature": 9.154534698643284, "radiation": 14.324879180688704, "temperature_seasonality": 789.0819087628421, "precipitation_seasonality": 41.381800223151416, "angle": 68.06129790184883, "chroma": 28.733675291954167, "outline": 1.0383327221936958}, "common_scale_sd": {"annual_rain": 654.5956734273515, "mean_temperature": 6.177209550004056, "radiation": 3.2156570083300156, "temperature_seasonality": 292.0144549507852, "precipitation_seasonality": 23.558244033102213, "angle": 42.7696742691359, "chroma": 13.542973597829107, "outline": 0.15286806112731482}, "primary_weight": "equal taxa; inverse within-taxon 100km photo density", "signed_family": 180, "distance_family": 96, "conditional_taxon_bootstrap": true, "spatial_block_and_partial_pooling_pending": true, "no_raw_exports": true, "no_main_or_part2_change": true}
```
