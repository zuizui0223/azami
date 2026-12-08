# Grid-free hierarchical within/between spatial model — verified results (2026-12-08 JST)

[Run 47950946750](https://github.com/zuizui0223/azami/actions/runs/47950946750), job 147088559809, source commit f8681bde968ab5c5e481e03b5c0e5f26cb1e55d1; success, four synthetic tests including dense covariance identity, historical S1 receipt/cleartext verification and all six fits. Artifact 16119442105, 8041 bytes, API digest sha256:2638b217637da407f2a4ad797996b2c00a8950635f103725515257fb62f2e819; ZIP bytes not independently hashed. The 45 primary Holm values were independently recomputed from printed p values (max absolute rounding discrepancy 1.4000001158365194e-10); 8/45 supported. All maximal per-trait records retained: angle 170066/244, chroma 186439/244, outline 176048/243. Global fixed joint z scales, unknown taxa retained, no artificial unknown section, no cells. Response-Vecchia Gaussian residual approximation (15 predecessors), section and taxon random intercepts and isotropic within-taxon slopes, common trait-specific residual covariance/range. Conditional REML and block sandwich on 154/154/153 modeled known-section or unmapped-taxon blocks; not full phylogenetic or geographic confounding control. No independent biological replication.

## Main results
Rain-angle within +.014046 [-.017756,.045849], among +.120807 [.071620,.169995] (Holm=.0001282), among-minus-within +.106761 [.054761,.158762] (Holm=.0032505). Annual rain-chroma within +.043588, among -.136755 (Holm=.016681), difference -.180343 (Holm=.0002335). Radiation-chroma within -.014681, among -.322822 (Holm=5.902e-8), difference -.308141 (Holm=5.763e-7). Mean-temperature chroma among-minus-within +.174676 (Holm=.02393); outline within-taxon temperature seasonality +.039975 (Holm=.006391). Within-taxon slope and among-taxon mean slope are different estimands; do not call these direct replications of the earlier cell-based pair contrasts. Positive rain-angle among taxa and contrast have support under the chosen clustered inference; not yet proof of broad within-species differentiation or adaptive response.

## Diagnostics and gates
All optimization statuses success. Rain-angle start objective difference 253.0008; outline difference 16.0013; chroma .00323. Chosen best converged solution is not certified global optimum. Approximate fitted Matérn scale parameter 8.362 km angle, 7.218 km chroma, 4998.333 km outline (upper bound; do not infer long biological correlation range). Nugget is observed residual, not pure local biological variance. The covariance field is within-taxon, not a cross-species phylogenetic or cross-species geographical field. Model-based SEs differ substantially from cluster score SEs. Need approximation/order/cluster influence checks and whole-range/broad/local climate decomposition before manuscript interpretation. No main, Part II or manuscript changes.

## Logged aggregate tables
### COVERAGE
```csv
trait,taxa,records,mapped_taxa,mapped_records,sections,singleton_taxa
angle,244,170066,100,163322,10,37
chroma,244,186439,100,179206,10,35
outline,243,176048,100,169143,10,34
```

### SIGNED
```csv
trait,spec,neighbors,level,axis,estimate,cluster_se,model_se,lo,hi,p,clusters,holm_p
angle,nonspatial,0,within_taxon,annual_rain,0.01187514484,0.016627629,0.02324556266,-0.02097423798,0.04472452766,,154,
angle,nonspatial,0,among_taxa,annual_rain,0.1207641449,0.024929889,0.03575283646,0.0715128976,0.1700153921,,154,
angle,nonspatial,0,among_minus_within,annual_rain,0.108889,0.02679503278,0.04264529867,0.05595299277,0.1618250073,,154,
angle,nonspatial,0,within_taxon,mean_temperature,0.03106918657,0.01690496205,0.02041420874,-0.002328092732,0.06446646588,,154,
angle,nonspatial,0,among_taxa,mean_temperature,-0.02808686562,0.02073407686,0.02978649677,-0.06904890705,0.01287517581,,154,
angle,nonspatial,0,among_minus_within,mean_temperature,-0.05915605219,0.02165868031,0.03611059828,-0.1019447312,-0.01636737314,,154,
angle,nonspatial,0,within_taxon,radiation,-0.03374122035,0.01476316217,0.02151990074,-0.06290718056,-0.00457526014,,154,
angle,nonspatial,0,among_taxa,radiation,0.01043521129,0.0237242012,0.03152928526,-0.03643409082,0.0573045134,,154,
angle,nonspatial,0,among_minus_within,radiation,0.04417643164,0.02939888626,0.03817331473,-0.01390372333,0.1022565866,,154,
angle,nonspatial,0,within_taxon,temperature_seasonality,-0.006770339774,0.02970000648,0.02405670039,-0.06544538494,0.05190470539,,154,
angle,nonspatial,0,among_taxa,temperature_seasonality,-0.002128271318,0.03567293784,0.03678594529,-0.07260338181,0.06834683918,,154,
angle,nonspatial,0,among_minus_within,temperature_seasonality,0.004642068456,0.03540138794,0.04395373254,-0.06529657069,0.07458070761,,154,
angle,nonspatial,0,within_taxon,precipitation_seasonality,-0.02672379705,0.02373965617,0.02087188654,-0.07362363186,0.02017603777,,154,
angle,nonspatial,0,among_taxa,precipitation_seasonality,0.05074772098,0.03182202231,0.03343306219,-0.01211955811,0.1136150001,,154,
angle,nonspatial,0,among_minus_within,precipitation_seasonality,0.07747151802,0.03452896663,0.03941326294,0.00925642597,0.1456866101,,154,
angle,vecchia15,15,within_taxon,annual_rain,0.01404606888,0.01609774455,0.02297816971,-0.01775647934,0.0458486171,0.3842762946,154,1
angle,vecchia15,15,among_taxa,annual_rain,0.1208074945,0.02489781513,0.03579827729,0.07161961206,0.1699953769,2.982267838e-06,154,0.000128237517
angle,vecchia15,15,among_minus_within,annual_rain,0.1067614256,0.02632139762,0.04250434547,0.05476112741,0.1587617238,7.928161197e-05,154,0.003250546091
angle,vecchia15,15,within_taxon,mean_temperature,0.03333587907,0.01604412007,0.02011707373,0.001639270853,0.06503248729,0.03940185904,154,1
angle,vecchia15,15,among_taxa,mean_temperature,-0.02823280724,0.02021003107,0.02966320736,-0.06815954889,0.01169393441,0.1644454501,154,1
angle,vecchia15,15,among_minus_within,mean_temperature,-0.06156868631,0.02145675176,0.03582170142,-0.1039584373,-0.01917893535,0.004694081432,154,0.1642928501
angle,vecchia15,15,within_taxon,radiation,-0.03421385927,0.01421925523,0.02115359955,-0.06230528219,-0.006122436339,0.01731375033,154,0.5367262601
angle,vecchia15,15,among_taxa,radiation,0.009859198498,0.02344846804,0.03133462935,-0.03646536786,0.05618376485,0.674737657,154,1
angle,vecchia15,15,among_minus_within,radiation,0.04407305776,0.02835088316,0.03779740159,-0.01193667244,0.100082788,0.1221177596,154,1
angle,vecchia15,15,within_taxon,temperature_seasonality,-0.003649203661,0.02707268438,0.02358109002,-0.05713373673,0.04983532941,0.8929528382,154,1
angle,vecchia15,15,among_taxa,temperature_seasonality,-0.002864485474,0.03534031756,0.03665157387,-0.07268247457,0.06695350362,0.9355046829,154,1
angle,vecchia15,15,among_minus_within,temperature_seasonality,0.0007847181866,0.03486904749,0.04358410594,-0.06810223434,0.06967167071,0.9820746695,154,1
angle,vecchia15,15,within_taxon,precipitation_seasonality,-0.02625302735,0.02361060424,0.02057855139,-0.07289790842,0.02039185372,0.2679180531,154,1
angle,vecchia15,15,among_taxa,precipitation_seasonality,0.04986327191,0.03166464701,0.03334295091,-0.01269309805,0.1124196419,0.1173842987,154,1
angle,vecchia15,15,among_minus_within,precipitation_seasonality,0.07611629926,0.03451178206,0.03917265086,0.007935156873,0.1442974416,0.02890947993,154,0.8383749181
chroma,nonspatial,0,within_taxon,annual_rain,0.05394437345,0.01971777862,0.03740098674,0.01499012097,0.09289862593,,154,
chroma,nonspatial,0,among_taxa,annual_rain,-0.1364218411,0.03787676777,0.05710647912,-0.2112508167,-0.06159286558,,154,
chroma,nonspatial,0,among_minus_within,annual_rain,-0.1903662146,0.03875756719,0.06826407376,-0.266935289,-0.1137971402,,154,
chroma,nonspatial,0,within_taxon,mean_temperature,-0.03403712281,0.01877326851,0.0314856566,-0.07112541026,0.00305116463,,154,
chroma,nonspatial,0,among_taxa,mean_temperature,0.13986051,0.04623386222,0.04740145193,0.0485213396,0.2311996805,,154,
chroma,nonspatial,0,among_minus_within,mean_temperature,0.1738976328,0.04925732118,0.05690557281,0.07658534617,0.2712099195,,154,
chroma,nonspatial,0,within_taxon,radiation,-0.02478997656,0.02140950255,0.03315451526,-0.06708638245,0.01750642932,,154,
chroma,nonspatial,0,among_taxa,radiation,-0.3206318414,0.04942692493,0.05666208976,-0.4182791955,-0.2229844872,,154,
chroma,nonspatial,0,among_minus_within,radiation,-0.2958418648,0.05259466742,0.06564917591,-0.3997473804,-0.1919363492,,154,
chroma,nonspatial,0,within_taxon,temperature_seasonality,-0.12600305,0.05903333068,0.03859500923,-0.2426287264,-0.009377373664,,154,
chroma,nonspatial,0,among_taxa,temperature_seasonality,-0.04299550943,0.07185361552,0.0588662392,-0.1849488164,0.09895779749,,154,
chroma,nonspatial,0,among_minus_within,temperature_seasonality,0.08300754058,0.05666980116,0.07039040315,-0.02894876974,0.1949638509,,154,
chroma,nonspatial,0,within_taxon,precipitation_seasonality,0.04013612165,0.02615541299,0.03273356602,-0.01153625894,0.09180850224,,154,
chroma,nonspatial,0,among_taxa,precipitation_seasonality,0.1107970084,0.05648529683,0.05320679692,-0.0007947969255,0.2223888138,,154,
chroma,nonspatial,0,among_minus_within,precipitation_seasonality,0.07066088678,0.05984395483,0.06246958927,-0.04756625079,0.1888880243,,154,
chroma,vecchia15,15,within_taxon,annual_rain,0.04358846829,0.01699812883,0.03377882941,0.01000712959,0.07716980699,0.01130094418,154,0.3729311579
chroma,vecchia15,15,among_taxa,annual_rain,-0.136754873,0.03797607838,0.057746623,-0.2117800456,-0.0617297003,0.0004277073288,154,0.01668058582
chroma,vecchia15,15,among_minus_within,annual_rain,-0.1803433412,0.03830472159,0.06679024163,-0.2560177782,-0.1046689043,5.560256943e-06,154,0.0002335307916
chroma,vecchia15,15,within_taxon,mean_temperature,-0.03610313911,0.01397975577,0.02781636398,-0.06372140923,-0.008484869002,0.01074528048,154,0.3653395364
chroma,vecchia15,15,among_taxa,mean_temperature,0.1385729651,0.04608824488,0.04759795418,0.04752147491,0.2296244554,0.003088129982,154,0.1111726793
chroma,vecchia15,15,among_minus_within,mean_temperature,0.1746761043,0.05004068397,0.05505166864,0.07581621365,0.2735359949,0.00062973201,154,0.02392981638
chroma,vecchia15,15,within_taxon,radiation,-0.01468093637,0.01895829702,0.0293686859,-0.05213476435,0.0227728916,0.4399007987,154,1
chroma,vecchia15,15,among_taxa,radiation,-0.3228216966,0.04996263554,0.05686811461,-0.4215273955,-0.2241159978,1.311592383e-09,154,5.902165725e-08
chroma,vecchia15,15,among_minus_within,radiation,-0.3081407603,0.05127727639,0.06393492797,-0.4094436509,-0.2068378697,1.309751064e-08,154,5.76290468e-07
chroma,vecchia15,15,within_taxon,temperature_seasonality,-0.1102623678,0.05302033591,0.03437966767,-0.2150088299,-0.005515905641,0.03922821143,154,1
chroma,vecchia15,15,among_taxa,temperature_seasonality,-0.04872705902,0.07198924025,0.05918585747,-0.1909483048,0.09349418681,0.4995131356,154,1
chroma,vecchia15,15,among_minus_within,temperature_seasonality,0.06153530875,0.04952205057,0.06844961912,-0.03629997474,0.1593705922,0.2159222104,154,1
chroma,vecchia15,15,within_taxon,precipitation_seasonality,0.04570828001,0.02265130898,0.02891880202,0.0009585733669,0.09045798666,0.04534852482,154,1
chroma,vecchia15,15,among_taxa,precipitation_seasonality,0.104810888,0.05635877576,0.05342338864,-0.006530963565,0.2161527395,0.06484692075,154,1
chroma,vecchia15,15,among_minus_within,precipitation_seasonality,0.05910260797,0.05972444194,0.06069727727,-0.05888842108,0.177093637,0.3239378144,154,1
outline,nonspatial,0,within_taxon,annual_rain,0.02769985471,0.0116243927,0.01426148457,0.004733612645,0.05066609677,,153,
outline,nonspatial,0,among_taxa,annual_rain,-0.02065023432,0.02182162016,0.03323364606,-0.06376307677,0.02246260814,,153,
outline,nonspatial,0,among_minus_within,annual_rain,-0.04835008903,0.01977922347,0.0361644186,-0.08742778073,-0.009272397316,,153,
outline,nonspatial,0,within_taxon,mean_temperature,0.008744967261,0.006737467233,0.01198681845,-0.00456620584,0.02205614036,,153,
outline,nonspatial,0,among_taxa,mean_temperature,0.01870359759,0.01823552195,0.02547413843,-0.0173242124,0.05473140758,,153,
outline,nonspatial,0,among_minus_within,mean_temperature,0.009958630329,0.02085802145,0.02815342866,-0.031250436,0.05116769666,,153,
outline,nonspatial,0,within_taxon,radiation,-0.0197772961,0.006927297609,0.01238978341,-0.03346351592,-0.006091076277,,153,
outline,nonspatial,0,among_taxa,radiation,0.01465247454,0.02986342939,0.02871058265,-0.04434852158,0.07365347066,,153,
outline,nonspatial,0,among_minus_within,radiation,0.03442977064,0.02841904508,0.03126986231,-0.02171756415,0.09057710543,,153,
outline,nonspatial,0,within_taxon,temperature_seasonality,0.03988805291,0.01100945763,0.01339172248,0.01813673433,0.0616393715,,153,
outline,nonspatial,0,among_taxa,temperature_seasonality,0.01266330245,0.03499160448,0.03257226965,-0.05646939805,0.08179600296,,153,
outline,nonspatial,0,among_minus_within,temperature_seasonality,-0.02722475046,0.03512450727,0.03521776514,-0.0966200262,0.04217052528,,153,
outline,nonspatial,0,within_taxon,precipitation_seasonality,0.0175291921,0.009017254605,0.01161724997,-0.0002861430727,0.03534452727,,153,
outline,nonspatial,0,among_taxa,precipitation_seasonality,-0.03100538985,0.02341973268,0.02920444503,-0.0772756135,0.0152648338,,153,
outline,nonspatial,0,among_minus_within,precipitation_seasonality,-0.04853458194,0.0225548685,0.03143024191,-0.09309609869,-0.003973065201,,153,
outline,vecchia15,15,within_taxon,annual_rain,0.02723729849,0.01152399533,0.01411403495,0.004469410893,0.05000518608,0.01936663847,153,0.580999154
outline,vecchia15,15,among_taxa,annual_rain,-0.02022099092,0.02182326282,0.03334246432,-0.06333707876,0.02289509692,0.3556137046,153,1
outline,vecchia15,15,among_minus_within,annual_rain,-0.04745828941,0.01954685469,0.03620547303,-0.08607689153,-0.008839687279,0.01635358693,153,0.5233147819
outline,vecchia15,15,within_taxon,mean_temperature,0.008796369303,0.006614579289,0.01182349054,-0.004272014833,0.02186475344,0.1855612782,153,1
outline,vecchia15,15,among_taxa,mean_temperature,0.01898435331,0.01801827675,0.02546505375,-0.01661424665,0.05458295327,0.2937305096,153,1
outline,vecchia15,15,among_minus_within,mean_temperature,0.01018798401,0.0204754206,0.02807450971,-0.03026518015,0.05064114816,0.6195051987,153,1
outline,vecchia15,15,within_taxon,radiation,-0.02084276927,0.006834367696,0.01213553454,-0.03434538802,-0.007340150509,0.002703164066,153,0.1000170704
outline,vecchia15,15,among_taxa,radiation,0.01505398134,0.02994428309,0.02876756124,-0.04410675693,0.07421471961,0.6158795811,153,1
outline,vecchia15,15,among_minus_within,radiation,0.03589675061,0.02872501802,0.03122181452,-0.02085509307,0.09264859428,0.2133414367,153,1
outline,vecchia15,15,within_taxon,temperature_seasonality,0.03997529264,0.01032357289,0.01305619814,0.01957907237,0.0603715129,0.0001597764469,153,0.006391057876
outline,vecchia15,15,among_taxa,temperature_seasonality,0.01304314856,0.03523390444,0.03261343752,-0.0565682625,0.08265455961,0.711758158,153,1
outline,vecchia15,15,among_minus_within,temperature_seasonality,-0.02693214408,0.03506192816,0.03512999225,-0.09620378264,0.04233949447,0.4436012351,153,1
outline,vecchia15,15,within_taxon,precipitation_seasonality,0.01794255328,0.009123473742,0.0114268852,-8.263838746e-05,0.03596774496,0.05104628551,153,1
outline,vecchia15,15,among_taxa,precipitation_seasonality,-0.0311045688,0.02344406541,0.02926606043,-0.07742286647,0.01521372886,0.1865789656,153,1
outline,vecchia15,15,among_minus_within,precipitation_seasonality,-0.04904712209,0.02240865176,0.0314175645,-0.09331975929,-0.004774484884,0.03014037624,153,0.8439305348
```

### VARIANCE
```csv
trait,spec,neighbors,component,variance_parameter,equal_taxon_nominal_variance,equal_record_nominal_variance,range_km
angle,nonspatial,0,taxon_intercept,0.06784316549,0.06784316549,0.06784316549,
angle,nonspatial,0,taxon_slope,0.006848901006,0.003341471751,0.008633840248,
angle,nonspatial,0,section_intercept,0.0001579521273,6.473447839e-05,0.0001516885052,
angle,nonspatial,0,section_slope,0.000688889325,0.0001848692391,0.0008540343191,
angle,nonspatial,0,spatial_gp_nominal,0,0,0,
angle,nonspatial,0,observation_nugget,1.085041413,1.085041413,1.085041413,
angle,vecchia15,15,taxon_intercept,0.0656714068,0.0656714068,0.0656714068,
angle,vecchia15,15,taxon_slope,0.005726726439,0.002793980319,0.007219208041,
angle,vecchia15,15,section_intercept,0.000101750336,4.170095739e-05,9.771540686e-05,
angle,vecchia15,15,section_slope,0.0006877277724,0.0001845575267,0.0008525943116,
angle,vecchia15,15,spatial_gp_nominal,0.02042272118,0.02042272118,0.02042272118,8.362036573
angle,vecchia15,15,observation_nugget,1.064997753,1.064997753,1.064997753,
chroma,nonspatial,0,taxon_intercept,0.2090483046,0.2090483046,0.2090483046,
chroma,nonspatial,0,taxon_slope,0.04476528039,0.02250244316,0.0561382097,
chroma,nonspatial,0,section_intercept,0.04276654345,0.01752727191,0.04110739269,
chroma,nonspatial,0,section_slope,0.0004323269303,0.0001169717352,0.0005332036601,
chroma,nonspatial,0,spatial_gp_nominal,0,0,0,
chroma,nonspatial,0,observation_nugget,1.257328918,1.257328918,1.257328918,
chroma,vecchia15,15,taxon_intercept,0.2012060106,0.2012060106,0.2012060106,
chroma,vecchia15,15,taxon_slope,0.02488770798,0.01251045966,0.03121060245,
chroma,vecchia15,15,section_intercept,0.04044011787,0.0165738188,0.03887122203,
chroma,vecchia15,15,section_slope,0.0003928248511,0.0001062839283,0.0004844843884,
chroma,vecchia15,15,spatial_gp_nominal,0.1188071793,0.1188071793,0.1188071793,7.218283695
chroma,vecchia15,15,observation_nugget,1.140824242,1.140824242,1.140824242,
outline,nonspatial,0,taxon_intercept,0.04229099526,0.04229099526,0.04229099526,
outline,nonspatial,0,taxon_slope,0.001313535894,0.0006587268377,0.001645880525,
outline,nonspatial,0,section_intercept,0.003356422377,0.001381243777,0.003224775914,
outline,nonspatial,0,section_slope,1.595138847e-05,4.330556194e-06,1.965247475e-05,
outline,nonspatial,0,spatial_gp_nominal,0,0,0,
outline,nonspatial,0,observation_nugget,1.175964535,1.175964535,1.175964535,
outline,vecchia15,15,taxon_intercept,0.04151575575,0.04151575575,0.04151575575,
outline,vecchia15,15,taxon_slope,0.001135287226,0.0005693366796,0.001422532223,
outline,vecchia15,15,section_intercept,0.003580660217,0.001473522723,0.003440218639,
outline,vecchia15,15,section_slope,1.530508684e-05,4.155095259e-06,1.885621638e-05,
outline,vecchia15,15,spatial_gp_nominal,0.003015207245,0.003015207245,0.003015207245,4998.333189
outline,vecchia15,15,observation_nugget,1.173067488,1.173067488,1.173067488,
```

### DIAGNOSTICS
```csv
trait,spec,converged,objective,iterations,evaluations,covariance_evaluations,clusters,start_objective_gap,both_starts_converged,boundaries
angle,nonspatial,True,184563.8067,14,140,1,154,0.1115868917,True,0
angle,vecchia15,True,184310.4888,29,364,156,154,253.0008419,True,0
chroma,nonspatial,True,230163.3055,11,120,1,154,0.05252558072,True,0
chroma,vecchia15,True,225689.2602,17,343,147,154,0.003229771622,True,0
outline,nonspatial,True,205020.6081,12,130,1,153,0.02198963896,True,0
outline,vecchia15,True,205004.5851,11,217,93,153,16.0012821,True,1
```
