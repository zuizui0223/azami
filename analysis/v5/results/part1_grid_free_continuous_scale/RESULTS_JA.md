# Grid-free continuous spatial scale — verified result (2026-12-08 JST)

[Run 47860649020](https://github.com/zuizui0223/azami/actions/runs/47860649020), job 146773522325, commit 7e4c8461afd90475c6f844aeca931074f45bb507 succeeded. Original S1 receipt/archive authenticated; all four cohorts processed. Artifact 16076813590, 46592 bytes, API SHA256 f8216b9f404afec3ca349fa34df7fa71111a45d5e7091079a445cd8c2e339695; ZIP bytes not independently hashed. Fixed global joint equal-taxon pooled climate and trait z-scores reused for all cohorts, kernels and complements. No cells or minimum record cutoff. Distinct-pair support joint 206 taxa/157786 records; singletons remain in global mean analysis. Exact small taxa and all-anchor importance integration in large taxa; whole-range moment relative error 0.0945% joint, 0.0591% angle, 0.0525% chroma, 0.0439% outline. Seven bandwidths are smooth weights, not spatial partitions.

Joint annual rain–angle far-minus-near at h=1000 km +.366436 [+.006157,+.554867], h=2500 km +.357441 [+.012650,+.509040]. Pointwise exploratory intervals, no new multiplicity correction; complement effective taxa 50.05 and 32.62 and mean mass .07713/.02025, respectively. Far slopes alone span zero; near slopes also span zero. The section-mapped analysis and matched coverage attribution are separate sensitivity diagnostics, not independent replications. No claim of true gravity-referenced posture, adaptation, independent individuals, full spatial/phylogenetic control or verified scale interaction. Main/Part II/manuscript unchanged.

## Log-rounded focal output
### KERNEL_SUPPORT
```csv
cohort,kernel,bandwidth_km,all_taxa,pair_taxa,records,records_in_pair_taxa,taxa_positive_kernel_mass,effective_taxa,estimate,lo,hi,p,valid
joint,whole_range_exact,0,242,206,157822,157786,206,206,1,1,1,,9999
joint,smooth_near,10,242,206,157822,157786,204,82.08419162,0.2226218971,0.1854368354,0.2607272235,,9999
joint,smooth_near,50,242,206,157822,157786,206,128.4489665,0.4195549419,0.3741807368,0.4639470427,,9999
joint,smooth_near,100,242,206,157822,157786,206,152.0988113,0.5461760958,0.5007555246,0.5899690619,,9999
joint,smooth_near,250,242,206,157822,157786,206,179.2839276,0.7218765486,0.6832534029,0.7588672144,,9999
joint,smooth_near,500,242,206,157822,157786,206,193.6833241,0.8393655333,0.810022941,0.8669302865,,9999
joint,smooth_near,1000,242,206,157822,157786,206,201.6068369,0.9228774875,0.903809156,0.9404682834,,9999
joint,smooth_near,2500,242,206,157822,157786,206,205.5319306,0.9797599933,0.9731561646,0.9856901897,,9999
joint,complement,10,242,206,157822,157786,206,183.3059708,0.7773864047,0.739280187,0.8145210043,,9999
joint,complement,50,242,206,157822,157786,206,156.6020284,0.5804533599,0.5360451,0.6258928796,,9999
joint,complement,100,242,206,157822,157786,206,136.1307126,0.453832206,0.4100182556,0.4992722699,,9999
joint,complement,250,242,206,157822,157786,206,102.8296267,0.2781317533,0.2411571232,0.3167894502,,9999
joint,complement,500,242,206,157822,157786,206,75.33531634,0.1606427685,0.1330316081,0.1900691385,,9999
joint,complement,1000,242,206,157822,157786,206,50.05344415,0.0771308143,0.05954484073,0.09614885757,,9999
joint,complement,2500,242,206,157822,157786,206,32.61959749,0.02024830854,0.0143233202,0.02688047512,,9999

```

### SIGNED
```csv
cohort,kernel,bandwidth_km,axis,trait,half1,half2,estimate,lo,hi,p,valid
joint,whole_range_exact,0,annual_rain,angle,0.06347987477,0.06347987477,0.06347987477,-0.09898387761,0.240057362,,9999
joint,smooth_near,10,annual_rain,angle,0.6135411821,0.6131841221,0.6133596029,-0.4652371789,1.720522169,,9999
joint,smooth_near,50,annual_rain,angle,0.04907935422,0.0471346046,0.04810708983,-0.209663697,0.3215289312,,9999
joint,smooth_near,100,annual_rain,angle,-0.02737467654,-0.02810688074,-0.02774063917,-0.215550979,0.1571355354,,9999
joint,smooth_near,250,annual_rain,angle,-0.05266071274,-0.05177015607,-0.05221589249,-0.194762828,0.08287917315,,9999
joint,smooth_near,500,annual_rain,angle,-0.05107107417,-0.05023023288,-0.05065285272,-0.1693960219,0.06407330371,,9999
joint,smooth_near,1000,annual_rain,angle,-0.01819276595,-0.01816528535,-0.01818301559,-0.1277556396,0.102200706,,9999
joint,smooth_near,2500,annual_rain,angle,0.03967819956,0.03932139428,0.03949612876,-0.1038551224,0.2021066212,,9999
joint,complement,10,annual_rain,angle,0.05649503784,0.05609586502,0.05629209141,-0.1068149309,0.2312528018,,9999
joint,complement,50,annual_rain,angle,0.06907652984,0.06899945373,0.06903345473,-0.09833689191,0.2545257375,,9999
joint,complement,100,annual_rain,angle,0.09751768203,0.09759889568,0.09755227708,-0.08491991219,0.2961926828,,9999
joint,complement,250,annual_rain,angle,0.1832938962,0.1826606272,0.1829701015,-0.06793892204,0.3968684865,,9999
joint,complement,500,annual_rain,angle,0.272321251,0.2717028266,0.2720049337,-0.03788397474,0.4876885616,,9999
joint,complement,1000,annual_rain,angle,0.3485266164,0.3479888658,0.3482528523,-0.01555621401,0.5485866946,,9999
joint,complement,2500,annual_rain,angle,0.397106749,0.3967693644,0.396936762,-0.00181044327,0.5807208688,,9999
```

### PAIRED_SCALE_CONTRAST
```csv
cohort,bandwidth_km,axis,trait,comparison,estimate,lo,hi,p,valid
joint,10,annual_rain,angle,smooth_near_minus_complement,0.5570675115,-0.5247542944,1.678546162,,9999
joint,50,annual_rain,angle,smooth_near_minus_complement,-0.02092636489,-0.3097724768,0.2859217456,,9999
joint,100,annual_rain,angle,smooth_near_minus_complement,-0.1252929162,-0.3792044768,0.1242214969,,9999
joint,250,annual_rain,angle,smooth_near_minus_complement,-0.235185994,-0.4806180198,0.05319611394,,9999
joint,500,annual_rain,angle,smooth_near_minus_complement,-0.3226577864,-0.5590740522,0.01195142562,,9999
joint,1000,annual_rain,angle,smooth_near_minus_complement,-0.3664358679,-0.5548670216,-0.006157228874,,9999
joint,2500,annual_rain,angle,smooth_near_minus_complement,-0.3574406333,-0.5090398985,-0.01264951887,,9999
```

### DISTANCE
```csv
cohort,kernel,bandwidth_km,trait,metric,half1,half2,estimate,lo,hi,p,valid
joint,whole_range_exact,0,joint3,ratio_to_taxon_whole_range,1,1,1,1,1,,9999
joint,smooth_near,10,joint3,ratio_to_taxon_whole_range,0.9974419065,0.9968989599,0.9971703918,0.9686664022,1.024147006,,9999
joint,smooth_near,50,joint3,ratio_to_taxon_whole_range,0.9964748391,0.9959795912,0.9962272332,0.9821317254,1.01027398,,9999
joint,smooth_near,100,joint3,ratio_to_taxon_whole_range,0.9970007805,0.9960005455,0.9965006558,0.9868904306,1.005953853,,9999
joint,smooth_near,250,joint3,ratio_to_taxon_whole_range,0.9974417053,0.9960628382,0.9967522163,0.9903625415,1.002871246,,9999
joint,smooth_near,500,joint3,ratio_to_taxon_whole_range,0.998626841,0.9975949496,0.998110866,0.9939664464,1.001992697,,9999
joint,smooth_near,1000,joint3,ratio_to_taxon_whole_range,0.9992930658,0.9985458784,0.9989194694,0.9967854934,1.000832144,,9999
joint,smooth_near,2500,joint3,ratio_to_taxon_whole_range,0.9999461577,0.9993037587,0.9996249671,0.9987395682,1.000528768,,9999
joint,complement,10,joint3,ratio_to_taxon_whole_range,1.001254001,1.000605148,1.000929606,0.9930897238,1.008953431,,9999
joint,complement,50,joint3,ratio_to_taxon_whole_range,1.00324679,1.00252666,1.002886732,0.9926168094,1.012957729,,9999
joint,complement,100,joint3,ratio_to_taxon_whole_range,1.004502536,1.004328851,1.004415703,0.9928607859,1.015867501,,9999
joint,complement,250,joint3,ratio_to_taxon_whole_range,1.008094583,1.009431608,1.008762858,0.9928033784,1.025251109,,9999
joint,complement,500,joint3,ratio_to_taxon_whole_range,1.00969353,1.011203406,1.010448052,0.9900175195,1.031397181,,9999
joint,complement,1000,joint3,ratio_to_taxon_whole_range,1.013707817,1.014554495,1.014130895,0.9919048212,1.036383425,,9999
joint,complement,2500,joint3,ratio_to_taxon_whole_range,1.022618172,1.022834893,1.022726459,0.9978620777,1.049715567,,9999
```

### INTEGRATION_CHECK
```csv
cohort,replicate,exact_taxa,importance_taxa,singleton_taxa,records,pair_evaluations,reference_mass,relative_moment_error
joint,half1,161,45,36,157786,5505090,1.000049131,0.001667118706
joint,half2,161,45,36,157786,5505090,0.9999674722,0.000996298375
joint,combined,161,45,36,157786,5505090,1.000008302,0.000944706632
angle,half1,161,46,37,170029,5921102,0.9997674125,0.001026471045
angle,half2,161,46,37,170029,5921102,0.9999718728,0.0005740598031
angle,combined,161,46,37,170029,5921102,0.9998696427,0.0005909955053
chroma,half1,161,48,35,186404,6410670,1.00005835,0.0007217126799
chroma,half2,161,48,35,186404,6410670,0.9998778602,0.00127147921
chroma,combined,161,48,35,186404,6410670,0.9999681054,0.0005251746948
outline,half1,162,47,34,176014,6068332,0.9999779927,0.0009837768297
outline,half2,162,47,34,176014,6068332,1.000015336,0.0004693710283
outline,combined,162,47,34,176014,6068332,0.9999966646,0.0004390987604

```
