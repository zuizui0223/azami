# Annual record-only frequency vs hard-state climatic breadth — completed (2026-12-10 JST)

Author continuation: frequency and conditional probability, annual climate, equal observation-record weights. Fixed retrospective design 371a28c, implementation 8a43c33, workflow f771b63. [Run48546263023](https://github.com/zuizui0223/azami/actions/runs/48546263023) job149151118935 SUCCESS. Synthetic tests and original PR251 ZIP hash/CRC checks succeeded. Original source ZIP16402494569 SHA256 678661afa97d0eae362dcc216ca4bb5e3afe7644c999cf33e0eb31c79cf42e94, original 161089 observations and 2016 state rows. Evaluated all 504 annual record-only whole-range introduced-vs-native state rows (seven fixed trait subsets, two background definitions and raw/common-availability), 56 summaries, 504 cross-table rows. All frequency, common-weight, original trait TV, breadth delta and state-weighted replay checks passed. Output artifact16405977550 API SHA256 20caa5ea708d6d0b555e3692001e2865b8aa58afe6db1529124858307148c24d, 81389 bytes. Actual successful logs read; new output ZIP not independently reopened here. No new raw fit, external plant data, observer weighting, seasonal model, or significance tests.

## All 27 fixed joint states per setting

Breadth = trace of covariance of the observed smoothed annual PC3 conditional climatic density, with common-availability reweighting for adjusted rows; no trait smoothing. Frequency = recorded state probability (adjusted mass for common-availability rows). Frequency change signed target minus native. Negative association does not establish adaptive trade-off or a causal link; categories are compositional and not independent.

|Species|Background|Adjustment|Frequency gain states broadening/all|Frequency loss states broadening/all|Median breadth ratio gain/loss|Range of all breadth ratios|Spearman frequency delta vs breadth delta|Spearman frequency delta vs breadth ratio|
|---|---|---|---|---|---|---|---:|---:|
|CA|buffer200km|common_availability|9/10|15/17|1.1025/1.1178|0.8583–1.3827|0.1526|0.1233|
|CA|buffer200km|raw|8/9|17/18|1.1052/1.1201|0.8978–1.3309|-0.1563|-0.1807|
|CA|full_WCVP|common_availability|7/11|11/16|1.0297/1.0267|0.7740–1.2813|0.1343|0.1398|
|CA|full_WCVP|raw|8/9|17/18|1.1052/1.1201|0.8978–1.3309|-0.1563|-0.1807|
|CV|buffer200km|common_availability|12/12|15/15|1.3427/1.3899|1.1745–1.6450|-0.5934|-0.4731|
|CV|buffer200km|raw|12/12|15/15|1.9067/1.9578|1.7700–2.2984|-0.5391|-0.4115|
|CV|full_WCVP|common_availability|11/11|16/16|1.4084/1.5131|1.3092–1.9232|-0.6374|-0.5018|
|CV|full_WCVP|raw|12/12|15/15|1.9067/1.9578|1.7700–2.2984|-0.5391|-0.4115|

CV every state broadens even as the frequency of 15/27 raw categories declines (15/27 buffer200km, 16/27 full WCVP after common-availability adjustment). The frequency-declining states have higher median breadth ratios than frequency-increasing states in all three distinct specifications. Spearman rho of signed frequency difference versus breadth increment is negative raw (-.5391), buffer200km (-.5934), full WCVP (-.6374); CA direction varies, with small adjusted positive associations. The two raw background rows repeat identical information, not independent replication. Within the common-availability buffer200km representation, CV declining states account for 75.61% of native and 68.44% of introduced phenotype mass; corresponding full WCVP 76.64% and 69.64%. Thus these are not only rare-state exceptions. Common-weighted mean breadth increments CV frequency gain/loss 1.2940/1.7156 (buffer), 1.7667/2.2719 (full WCVP). All states have original source ESS8, but no independent observations or sampling intervals for these signs. Do not conflate reduced relative frequency with lower absolute abundance.

## Single-trait states (all settings)

|Species|Background|Adjustment|Trait|State|Native frequency (%)|Introduced frequency (%)|Difference (pp)|Climate breadth ratio|Conditional climate TV|
|---|---|---|---|---|---:|---:|---:|---:|---:|
|CA|buffer200km|raw|chroma|low|19.734|18.715|-1.019|1.0816|0.7607|
|CA|buffer200km|raw|chroma|middle|60.292|60.455|0.163|1.0907|0.7475|
|CA|buffer200km|raw|chroma|high|19.974|20.830|0.856|1.1267|0.7606|
|CA|buffer200km|common_availability|chroma|low|19.363|18.179|-1.184|1.1091|0.5247|
|CA|buffer200km|common_availability|chroma|middle|60.868|60.392|-0.476|1.1048|0.5164|
|CA|buffer200km|common_availability|chroma|high|19.769|21.429|1.660|1.1090|0.5493|
|CA|buffer200km|raw|angle|low|20.000|16.788|-3.212|1.1081|0.7548|
|CA|buffer200km|raw|angle|middle|60.000|63.432|3.432|1.0945|0.7465|
|CA|buffer200km|raw|angle|high|20.000|19.780|-0.220|1.0825|0.7682|
|CA|buffer200km|common_availability|angle|low|20.349|16.416|-3.933|1.0649|0.5292|
|CA|buffer200km|common_availability|angle|middle|60.566|64.258|3.692|1.1096|0.5205|
|CA|buffer200km|common_availability|angle|high|19.085|19.326|0.241|1.1356|0.5301|
|CA|buffer200km|raw|outline|low|20.000|20.889|0.889|1.0787|0.7600|
|CA|buffer200km|raw|outline|middle|60.000|61.441|1.441|1.0920|0.7475|
|CA|buffer200km|raw|outline|high|20.000|17.670|-2.330|1.1273|0.7595|
|CA|buffer200km|common_availability|outline|low|19.702|20.987|1.284|1.0792|0.5340|
|CA|buffer200km|common_availability|outline|middle|60.307|61.700|1.392|1.1141|0.5171|
|CA|buffer200km|common_availability|outline|high|19.990|17.314|-2.677|1.1075|0.5345|
|CA|full_WCVP|raw|chroma|low|19.734|18.715|-1.019|1.0816|0.7607|
|CA|full_WCVP|raw|chroma|middle|60.292|60.455|0.163|1.0907|0.7475|
|CA|full_WCVP|raw|chroma|high|19.974|20.830|0.856|1.1267|0.7606|
|CA|full_WCVP|common_availability|chroma|low|19.308|18.289|-1.020|1.0196|0.5292|
|CA|full_WCVP|common_availability|chroma|middle|60.949|60.406|-0.543|1.0198|0.5212|
|CA|full_WCVP|common_availability|chroma|high|19.743|21.306|1.563|1.0298|0.5532|
|CA|full_WCVP|raw|angle|low|20.000|16.788|-3.212|1.1081|0.7548|
|CA|full_WCVP|raw|angle|middle|60.000|63.432|3.432|1.0945|0.7465|
|CA|full_WCVP|raw|angle|high|20.000|19.780|-0.220|1.0825|0.7682|
|CA|full_WCVP|common_availability|angle|low|20.370|16.509|-3.861|0.9864|0.5356|
|CA|full_WCVP|common_availability|angle|middle|60.687|64.058|3.371|1.0249|0.5250|
|CA|full_WCVP|common_availability|angle|high|18.943|19.433|0.490|1.0474|0.5328|
|CA|full_WCVP|raw|outline|low|20.000|20.889|0.889|1.0787|0.7600|
|CA|full_WCVP|raw|outline|middle|60.000|61.441|1.441|1.0920|0.7475|
|CA|full_WCVP|raw|outline|high|20.000|17.670|-2.330|1.1273|0.7595|
|CA|full_WCVP|common_availability|outline|low|19.656|20.948|1.292|1.0002|0.5369|
|CA|full_WCVP|common_availability|outline|middle|60.387|61.624|1.238|1.0282|0.5219|
|CA|full_WCVP|common_availability|outline|high|19.957|17.428|-2.530|1.0224|0.5400|
|CV|buffer200km|raw|chroma|low|20.000|15.927|-4.073|2.1151|0.6459|
|CV|buffer200km|raw|chroma|middle|60.010|58.275|-1.735|1.9076|0.6180|
|CV|buffer200km|raw|chroma|high|19.990|25.798|5.808|1.8449|0.6132|
|CV|buffer200km|common_availability|chroma|low|18.438|16.106|-2.332|1.5083|0.3412|
|CV|buffer200km|common_availability|chroma|middle|61.776|56.988|-4.788|1.3709|0.3255|
|CV|buffer200km|common_availability|chroma|high|19.786|26.906|7.119|1.2654|0.3369|
|CV|buffer200km|raw|angle|low|20.000|20.480|0.480|1.8910|0.6207|
|CV|buffer200km|raw|angle|middle|60.000|59.748|-0.252|1.9226|0.6182|
|CV|buffer200km|raw|angle|high|20.000|19.772|-0.228|1.9598|0.6241|
|CV|buffer200km|common_availability|angle|low|20.000|20.481|0.481|1.3370|0.3222|
|CV|buffer200km|common_availability|angle|middle|60.666|59.438|-1.228|1.3662|0.3265|
|CV|buffer200km|common_availability|angle|high|19.334|20.081|0.747|1.3798|0.3236|
|CV|buffer200km|raw|outline|low|20.000|20.480|0.480|1.9760|0.6174|
|CV|buffer200km|raw|outline|middle|60.000|59.441|-0.559|1.9184|0.6228|
|CV|buffer200km|raw|outline|high|20.000|20.078|0.078|1.8868|0.6140|
|CV|buffer200km|common_availability|outline|low|19.961|20.623|0.662|1.3992|0.3265|
|CV|buffer200km|common_availability|outline|middle|60.120|58.954|-1.166|1.3617|0.3288|
|CV|buffer200km|common_availability|outline|high|19.919|20.423|0.504|1.3269|0.3120|
|CV|full_WCVP|raw|chroma|low|20.000|15.927|-4.073|2.1151|0.6459|
|CV|full_WCVP|raw|chroma|middle|60.010|58.275|-1.735|1.9076|0.6180|
|CV|full_WCVP|raw|chroma|high|19.990|25.798|5.808|1.8449|0.6132|
|CV|full_WCVP|common_availability|chroma|low|18.646|16.064|-2.582|1.6174|0.3649|
|CV|full_WCVP|common_availability|chroma|middle|61.593|57.218|-4.375|1.4923|0.3507|
|CV|full_WCVP|common_availability|chroma|high|19.761|26.718|6.957|1.3781|0.3553|
|CV|full_WCVP|raw|angle|low|20.000|20.480|0.480|1.8910|0.6207|
|CV|full_WCVP|raw|angle|middle|60.000|59.748|-0.252|1.9226|0.6182|
|CV|full_WCVP|raw|angle|high|20.000|19.772|-0.228|1.9598|0.6241|
|CV|full_WCVP|common_availability|angle|low|20.021|20.471|0.450|1.4532|0.3444|
|CV|full_WCVP|common_availability|angle|middle|60.650|59.525|-1.125|1.4853|0.3504|
|CV|full_WCVP|common_availability|angle|high|19.330|20.004|0.674|1.4962|0.3450|
|CV|full_WCVP|raw|outline|low|20.000|20.480|0.480|1.9760|0.6174|
|CV|full_WCVP|raw|outline|middle|60.000|59.441|-0.559|1.9184|0.6228|
|CV|full_WCVP|raw|outline|high|20.000|20.078|0.078|1.8868|0.6140|
|CV|full_WCVP|common_availability|outline|low|19.928|20.606|0.678|1.5204|0.3488|
|CV|full_WCVP|common_availability|outline|middle|60.145|59.031|-1.114|1.4784|0.3527|
|CV|full_WCVP|common_availability|outline|high|19.927|20.363|0.436|1.4463|0.3337|

In CV buffer200km common availability, low chroma mass 18.438%→16.106% but breadth ratio1.5083; middle chroma61.776%→56.988%, ratio1.3709; high chroma19.786%→26.906%, ratio1.2654. This illustrates that frequency redistribution and occupation of a broader range of climates need not move in the same direction. PR250 and PR251 identify conditional climate distribution differences rather than phenotype weights as the main arithmetic term in total CV breadth gain. PR236 regional frequency–excess participation analysis is a separate, complementary estimand. The present cross-tab is a direct new summary of the same dataset, not an independent biological replication, nor physiological tolerance or selection. Existing native reference is contemporary, not ancestral. Within versus among geographical regions of conditional breadth remains unresolved because the PR251 pooled state aggregate lacks that dimension. Previous PR246 v0.3 private-source HTTP403 blocker preserved; no alternate-access attempt. No original estimators, Part I, main or manuscript changes.
