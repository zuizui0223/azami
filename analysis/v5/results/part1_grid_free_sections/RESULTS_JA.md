# Grid-free section A/B — verified result (2026-12-08 JST)

[Run 47861970147](https://github.com/zuizui0223/azami/actions/runs/47861970147), job 146778164506, commit 4927d44df5380f6af39e35f129be6a5e0faa4841; all steps completed successfully, 4 synthetic tests passed, original archive/receipt authentication passed. Artifact 16078238003, 291685 bytes, API/log digest sha256:05febf28f3407c1f63c095330b887ce9b7887bd875322397fe591711c859c989; independent ZIP bytes not hashed here. All 30 logged primary signed Holm values independently recalculated, max error 0, supports 0/30. The joint-distance log extract contains only joint3 and joint2, so do not infer the entire 20-test family from this extract. No geographic cells or minimum observation cutoff. Prior global result remains the primary reference.

## Coverage and variance
100/242 taxon names with explicit historical section correspondence; 151626/157822 joint observations, 10 scheme-prefixed section groups. 142 unmapped taxa (6196 observations) remain in global analysis. Do not invent a section or conflate historical regional concepts. Equal-taxon mapped joint variance share: within taxon .755933 [.708245,.802227], among taxa within section .210121 [.155435,.252600], among sections .033946 [.024586,.063426]. Conditional on observed mapped taxa and fixed classification; observational/photo variance, not genetic. Among-taxon mean sample variance partition unique climate .096513, unique section .093005, shared .046080, unexplained .764402; not causal or out-of-sample explanatory power.

## Climate and signed hierarchy
Mapped equal-taxon rain–angle within taxon .016581 [-.074902,.107494], among taxa .147143 [.031480,.257803], same-section taxon mean .065164 [-.151996,.310370], Holm30=1. Equal-section within taxon .138986 [.084895,.247491] is a weighting sensitivity and not supported by the matched >=3 taxa section scope (.010495 [-.076451,.117198]); small sections and single-species sections strongly influence the all-section estimand. Among-taxon rain–chroma -.231164 and radiation–chroma -.354001; after section centering -.281635 [-.637835,.002485], -.340149 [-.553875,-.118654] (Holm30 1/.078). Section-adjusted among-minus-within differences -.296839 and -.316820, both no Holm support. Global 242-taxon signed effects and contrasts are not erased but not demonstrated independent of section. Within and between-section group distances remain direction-neutral; joint contrasts have intervals spanning zero and Holm=1. Full results in artifact. Section-specific points and small-stratum support must not be treated as independent confirmation. Separate section continuous-space run 47862289253 launched; no claim yet at this record's creation. Main, Part II and prior results unchanged.

## Logged coverage and selected aggregate output
### SECTION_COVERAGE
```csv
cohort,section,taxa,records
joint,ALL_ELIGIBLE,242,157822
joint,America_Petrak1917:Dermatolepis,1,1
joint,America_Petrak1917:Echenais,3,260
joint,America_Petrak1917:Erythrolaena,5,3228
joint,America_Petrak1917:Onotrophe,39,46510
joint,EastAsia_Kitamura_Kadota:Onotrophe,16,1616
joint,EastAsia_Kitamura_Kadota:Pseudoeriolepis,2,143
joint,EastAsia_Kitamura_Kadota:Spanioptilon,1,48
joint,WestEurasia_traditional:Cephalonoplos,1,45875
joint,WestEurasia_traditional:Cirsium,29,23174
joint,WestEurasia_traditional:Eriolepis,3,30771
joint,unmapped,142,6196
angle,ALL_ELIGIBLE,244,170066
angle,America_Petrak1917:Dermatolepis,1,1
angle,America_Petrak1917:Echenais,3,274
angle,America_Petrak1917:Erythrolaena,5,3472
angle,America_Petrak1917:Onotrophe,39,49540
angle,EastAsia_Kitamura_Kadota:Onotrophe,16,1775
angle,EastAsia_Kitamura_Kadota:Pseudoeriolepis,2,156
angle,EastAsia_Kitamura_Kadota:Spanioptilon,1,48
angle,WestEurasia_traditional:Cephalonoplos,1,49072
angle,WestEurasia_traditional:Cirsium,29,25129
angle,WestEurasia_traditional:Eriolepis,3,33855
angle,unmapped,144,6744
chroma,ALL_ELIGIBLE,244,186439
chroma,America_Petrak1917:Dermatolepis,1,1
chroma,America_Petrak1917:Echenais,3,279
chroma,America_Petrak1917:Erythrolaena,5,3622
chroma,America_Petrak1917:Onotrophe,39,55219
chroma,EastAsia_Kitamura_Kadota:Onotrophe,16,1928
chroma,EastAsia_Kitamura_Kadota:Pseudoeriolepis,2,168
chroma,EastAsia_Kitamura_Kadota:Spanioptilon,1,53
chroma,WestEurasia_traditional:Cephalonoplos,1,53155
chroma,WestEurasia_traditional:Cirsium,29,27456
chroma,WestEurasia_traditional:Eriolepis,3,37325
chroma,unmapped,144,7233
outline,ALL_ELIGIBLE,243,176048
outline,America_Petrak1917:Dermatolepis,1,1
outline,America_Petrak1917:Echenais,3,269
outline,America_Petrak1917:Erythrolaena,5,3440
outline,America_Petrak1917:Onotrophe,39,52777
outline,EastAsia_Kitamura_Kadota:Onotrophe,16,1839
outline,EastAsia_Kitamura_Kadota:Pseudoeriolepis,2,157
outline,EastAsia_Kitamura_Kadota:Spanioptilon,1,55
outline,WestEurasia_traditional:Cephalonoplos,1,49878
outline,WestEurasia_traditional:Cirsium,29,26210
outline,WestEurasia_traditional:Eriolepis,3,34517
outline,unmapped,143,6905
```

### VARIANCE
```csv
cohort,scope,taxa,sections,records,level,trait,metric,estimate,lo,hi,p,valid
joint,mapped_equal_taxon,100,10,151626,within_taxon,joint3,variance_share,0.7559328618,0.7082445812,0.8022273309,,9999
joint,mapped_equal_taxon,100,10,151626,among_taxa,joint3,variance_share,0.2440671382,0.1977726691,0.2917554188,,9999
joint,mapped_equal_taxon,100,10,151626,within_section_mean,joint3,variance_share,0.2101210301,0.1554347288,0.2525999339,,9999
joint,mapped_equal_taxon,100,10,151626,among_sections,joint3,variance_share,0.0339461081,0.02458633042,0.06342628591,,9999
joint,mapped_equal_section,100,10,151626,within_taxon,joint3,variance_share,0.805161341,0.7827719789,0.8275813426,,9999
joint,mapped_equal_section,100,10,151626,among_taxa,joint3,variance_share,0.194838659,0.1724186574,0.2172280211,,9999
joint,mapped_equal_section,100,10,151626,within_section_mean,joint3,variance_share,0.1033736197,0.07326721378,0.1148309541,,9999
joint,mapped_equal_section,100,10,151626,among_sections,joint3,variance_share,0.09146503926,0.08718264421,0.1171901244,,9999
joint,supported_equal_taxon,95,6,105559,within_taxon,joint3,variance_share,0.7536919926,0.7037362854,0.8021232041,,9999
joint,supported_equal_taxon,95,6,105559,among_taxa,joint3,variance_share,0.2463080074,0.1978767959,0.2962637146,,9999
joint,supported_equal_taxon,95,6,105559,within_section_mean,joint3,variance_share,0.2195763055,0.1626557042,0.2645306133,,9999
joint,supported_equal_taxon,95,6,105559,among_sections,joint3,variance_share,0.02673170194,0.01636317242,0.05715144561,,9999
joint,supported_equal_section,95,6,105559,within_taxon,joint3,variance_share,0.8100122012,0.7757106645,0.8453862141,,9999
joint,supported_equal_section,95,6,105559,among_taxa,joint3,variance_share,0.1899877988,0.1546137859,0.2242893355,,9999
joint,supported_equal_section,95,6,105559,within_section_mean,joint3,variance_share,0.1560863732,0.1119016474,0.1772851343,,9999
joint,supported_equal_section,95,6,105559,among_sections,joint3,variance_share,0.03390142565,0.02403648774,0.07178129576,,9999
```

### CLIMATE_SECTION_PARTITION
```csv
cohort,scope,taxa,sections,records,component,estimate,lo,hi,p,valid
joint,mapped_equal_taxon,100,10,151626,unique_climate,0.09651307237,0.06853909156,0.2140343484,,9999
joint,mapped_equal_taxon,100,10,151626,unique_section,0.09300507856,0.08410749082,0.1821220953,,9999
joint,mapped_equal_taxon,100,10,151626,shared,0.04608004512,-0.01975234921,0.1200693103,,9999
joint,mapped_equal_taxon,100,10,151626,unexplained,0.7644018039,0.5868043925,0.788469063,,9999
joint,mapped_equal_section,100,10,151626,unique_climate,0.07727760869,0.05270395997,0.1423691716,,9999
joint,mapped_equal_section,100,10,151626,unique_section,0.3795585529,0.3232586525,0.4988524062,,9999
joint,mapped_equal_section,100,10,151626,shared,0.08988134035,0.03631968885,0.196812088,,9999
joint,mapped_equal_section,100,10,151626,unexplained,0.4532824981,0.31151066,0.4628804537,,9999
joint,supported_equal_taxon,95,6,105559,unique_climate,0.1027285796,0.07257265733,0.2269066719,,9999
joint,supported_equal_taxon,95,6,105559,unique_section,0.05386648739,0.04048291742,0.1393411593,,9999
joint,supported_equal_taxon,95,6,105559,shared,0.05466308183,-0.007789411342,0.1357167517,,9999
joint,supported_equal_taxon,95,6,105559,unexplained,0.7887418512,0.6083675091,0.8155469801,,9999
joint,supported_equal_section,95,6,105559,unique_climate,0.1288759943,0.08580494758,0.2364130419,,9999
joint,supported_equal_section,95,6,105559,unique_section,0.1355435213,0.09048078304,0.2597672321,,9999
joint,supported_equal_section,95,6,105559,shared,0.04289649358,-0.01349267682,0.171275134,,9999
joint,supported_equal_section,95,6,105559,unexplained,0.6926839907,0.4903570343,0.7183564816,,9999
```

### PAIR_SUPPORT
```csv
cohort,level,scope,taxa,sections,groups,record_pairs,strata
joint,within_taxon,mapped_equal_taxon,91,9,91,1719830357,9
joint,within_taxon,mapped_equal_section,91,9,91,1719830357,9
joint,within_taxon,supported_equal_taxon,87,6,87,667588383,6
joint,within_taxon,supported_equal_section,87,6,87,667588383,6
joint,cross_taxon_pair_centered,mapped_equal_taxon,100,10,4950,9775315768,52
joint,cross_taxon_pair_centered,mapped_equal_section,100,10,4950,9775315768,52
joint,cross_taxon_pair_centered,supported_equal_taxon,95,6,4465,4903710078,21
joint,cross_taxon_pair_centered,supported_equal_section,95,6,4465,4903710078,21
joint,cross_taxon_pair_centered,same_section,97,7,1284,1162446948,7
joint,cross_taxon_pair_centered,different_section,100,10,3666,8612868820,45
joint,between_taxon_means,mapped_equal_taxon,100,10,4950,9775315768,52
joint,between_taxon_means,mapped_equal_section,100,10,4950,9775315768,52
joint,between_taxon_means,supported_equal_taxon,95,6,4465,4903710078,21
joint,between_taxon_means,supported_equal_section,95,6,4465,4903710078,21
joint,between_taxon_means,same_section,97,7,1284,1162446948,7
joint,between_taxon_means,different_section,100,10,3666,8612868820,45
```

