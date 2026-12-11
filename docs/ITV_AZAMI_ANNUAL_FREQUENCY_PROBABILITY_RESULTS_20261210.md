# Annual record-only floral frequency and conditional probability — completed (2026-12-10 JST)

Author requested frequencies and probabilities, annual climate and all records equally weighted, descriptive pattern first. Design a149b679, implementation 9b24b541, workflow f79a4970. Run [48527719609](https://github.com/zuizui0223/azami/actions/runs/48527719609), job149086747155 SUCCESS, self-tests and archive verification complete. Original PR243 ZIP 16386221015 SHA256 a1abe903f072fad54748e1b3ff971c64a83d937b6745fbe13f2887b872699ec3 verified, six ZIP members CRC checked, COMPLETE receipt. Original 161089 observations, 215 comparison groups, 1935 category rows, 90 summaries, all three traits and all low/middle/high categories. All full/shared/excess probability identities, Bayes identities, original tails and missing-mass bounds verified in code. New aggregate artifact 16398380906 API SHA256 0124fc7c0a35a1ebbff28bc30c60d1e9ddf70597a293cba52f1dbf4538fb4538, 441133 bytes; actual successful logs read, new ZIP not independently reopened. No raw-data access, new model fit or external trait data.

## Whole range (all probabilities expressed as percentages)

T = native-defined trait category; S = shared smoothed climate probability mass; X = each arm's own excess probability mass. Shared mass alpha equal across arms, CA .2480170084, CV .3804675544. Baseline X mass therefore CA 75.1983%, CV 61.9532%. X is density surplus, not a hard novelty threshold or evidence of historical establishment. The two arms' X distributions differ. A probability is the distribution of photographed records under soft climate membership, not demographic survival, colonization, selection or fitness.

|Species|Trait|Category|Native P(T)|Intro P(T)|Intro P(T|S)|Intro P(T|X)|Intro P(X|T)|Native P(X|T)|Intro P(X|T)/P(X)|Native-transport P(T) bounds|Native-transport P(X|T) outer bounds|
|---|---|---|---:|---:|---:|---:|---:|---:|---:|---|---|
|CA|angle|low|20.000|16.788|16.753|16.799|75.250|75.363|1.00069|19.411–20.434|74.491–75.864|
|CA|angle|middle|60.000|63.432|63.772|63.320|75.065|74.731|0.99823|61.376–62.399|75.295–75.731|
|CA|angle|high|20.000|19.780|19.475|19.880|75.581|76.434|1.00509|18.190–19.213|73.969–75.455|
|CA|chroma|low|19.734|18.715|18.216|18.880|75.860|75.447|1.00880|19.319–20.342|74.804–76.168|
|CA|chroma|middle|60.292|60.455|60.675|60.383|75.108|74.718|0.99880|61.257–62.280|75.103–75.544|
|CA|chroma|high|19.974|20.830|21.109|20.737|74.865|76.401|0.99557|18.401–19.424|74.288–75.742|
|CA|outline|low|20.000|20.889|20.577|20.991|75.568|75.675|1.00492|19.166–20.189|74.510–75.898|
|CA|outline|middle|60.000|61.441|62.023|61.249|74.963|74.934|0.99688|60.892–61.915|75.287–75.727|
|CA|outline|high|20.000|17.670|17.400|17.759|75.577|75.516|1.00504|18.919–19.942|74.016–75.445|
|CV|angle|low|20.000|20.480|20.780|20.296|61.396|62.033|0.99100|18.626–23.978|59.125–68.299|
|CV|angle|middle|60.000|59.748|59.142|60.119|62.339|61.693|1.00622|56.523–61.875|59.344–62.877|
|CV|angle|high|20.000|19.772|20.078|19.585|61.366|62.655|0.99052|19.499–24.852|61.594–69.921|
|CV|chroma|low|20.000|15.927|15.948|15.914|61.903|64.307|0.99919|17.540–22.892|59.188–68.784|
|CV|chroma|middle|60.010|58.275|56.181|59.561|63.321|60.952|1.02207|60.793–66.145|61.461–64.597|
|CV|chroma|high|19.990|25.798|27.871|24.525|58.895|62.604|0.95064|16.315–21.667|54.076–65.460|
|CV|outline|low|20.000|20.480|20.541|20.443|61.840|61.761|0.99817|18.427–23.779|58.402–67.813|
|CV|outline|middle|60.000|59.441|58.645|59.930|62.463|62.053|1.00823|57.035–62.388|60.080–63.522|
|CV|outline|high|20.000|20.078|20.814|19.627|60.560|61.846|0.97751|19.186–24.538|60.139–68.885|

CA middle angle frequency increases 3.432 pp overall and 5.468 pp at equal regional weight; 48/50 introduced regional contrasts positive, vs 20/40 native. All CA reverse climate probabilities close to baseline; no general preferential excess occupancy. CV high chroma frequency +5.808 pp, low chroma -4.073 pp overall. High chroma introduced P(T|S)=27.8714%, P(T|X)=24.5247%; both higher than contemporary native corresponding components (19.6483%,20.2002%), but components X differ in climate. Intro reverse high-chroma P(X|T)=58.8954%, below 61.9532% baseline (ratio .95064); low-chroma 61.9032% approximately baseline; middle-chroma 63.3206%. At identical shared smoothed climate mass, high-chroma frequency is +8.2232 pp, low-chroma -2.8149 pp. High-chroma increase decomposition +3.1287 pp shared +2.6792 pp excess; low-chroma deficit -1.0710 pp shared -3.0024 pp excess. Do not call excess contribution evidence that high-chroma individuals preferentially entered novel climate: it depends on mass and baseline. Native-transport CV high frequency predicted 16.3149–21.6672%, actual25.7980%; low predicted17.5398–22.8920%, actual15.9267%; reverse chroma probabilities fall within outer bounds. Bounds allow unsupported climate frequencies to vary, not uncertainty in estimated native conditional response; they are not confidence intervals or proof of biological response change.

## All TDWG3 summaries

Equal region mean, within-region equal-record weights, inherited PR243 roster (CA 50 introduced/40 native, CV74/37). For native leave-out the target is native held-out, not introduced. Counts use 1e-9 tolerance, ties retained; all region results archived. P(X|T)/P(X) near one means weak enrichment at this scale, not evidence of equivalence. 
|Species|Comparison|Trait|Category|Regions|Target minus reference frequency pp|Increase/Decrease|Target P(T|X)-P(T|S) pp|Target mean excess enrichment ratio|Enriched/Depleted|
|---|---|---|---|---:|---:|---|---:|---:|---|
|CA|intro|angle|low|50|-3.411|8/41|-0.300|1.001100|27/23|
|CA|intro|angle|middle|50|5.468|48/2|-0.240|0.999430|22/28|
|CA|intro|angle|high|50|-2.057|21/29|0.540|1.001683|32/18|
|CA|intro|chroma|low|50|-2.139|14/36|0.235|0.998228|26/24|
|CA|intro|chroma|middle|50|2.424|36/14|0.921|1.001739|35/15|
|CA|intro|chroma|high|50|-0.285|24/26|-1.155|0.996525|12/38|
|CA|intro|outline|low|50|0.100|33/17|-0.356|1.001862|26/24|
|CA|intro|outline|middle|50|2.668|38/12|0.227|0.999732|24/26|
|CA|intro|outline|high|50|-2.767|5/45|0.130|0.999923|29/21|
|CA|native control|angle|low|40|-0.412|19/21|-0.606|0.998899|26/14|
|CA|native control|angle|middle|40|0.816|20/19|0.306|1.000506|18/22|
|CA|native control|angle|high|40|-0.404|19/21|0.299|0.995941|19/21|
|CA|native control|chroma|low|40|0.228|19/21|0.510|0.999649|25/15|
|CA|native control|chroma|middle|40|0.420|24/16|-0.154|1.001055|20/20|
|CA|native control|chroma|high|40|-0.649|13/27|-0.356|0.999001|18/22|
|CA|native control|outline|low|40|-0.645|15/25|-1.086|0.992053|17/23|
|CA|native control|outline|middle|40|0.643|23/17|1.209|1.001652|22/18|
|CA|native control|outline|high|40|0.002|20/19|-0.123|1.000718|21/19|
|CV|intro|angle|low|74|0.748|41/33|-0.412|0.997927|35/39|
|CV|intro|angle|middle|74|-0.096|37/37|-0.334|1.000535|37/37|
|CV|intro|angle|high|74|-0.651|32/41|0.745|1.000482|44/30|
|CV|intro|chroma|low|74|-4.469|12/62|0.311|1.000503|41/33|
|CV|intro|chroma|middle|74|-0.474|33/41|0.038|1.000278|32/42|
|CV|intro|chroma|high|74|4.943|57/17|-0.349|0.998315|36/38|
|CV|intro|outline|low|74|0.150|41/32|1.068|1.003394|49/25|
|CV|intro|outline|middle|74|0.426|36/38|-0.419|0.999579|31/43|
|CV|intro|outline|high|74|-0.576|33/41|-0.649|0.996512|33/41|
|CV|native control|angle|low|37|0.739|23/13|-1.200|0.993060|16/21|
|CV|native control|angle|middle|37|0.425|22/15|0.630|1.001059|19/18|
|CV|native control|angle|high|37|-1.165|11/26|0.569|1.002851|22/14|
|CV|native control|chroma|low|37|-0.937|15/22|0.322|1.005583|23/14|
|CV|native control|chroma|middle|37|1.274|20/17|0.800|1.002640|18/19|
|CV|native control|chroma|high|37|-0.337|20/17|-1.122|0.989934|17/20|
|CV|native control|outline|low|37|0.220|17/18|-0.649|0.992987|16/21|
|CV|native control|outline|middle|37|-0.005|16/21|1.296|1.003166|18/19|
|CV|native control|outline|high|37|-0.216|21/16|-0.647|0.996927|16/21|

CV high-chroma frequency increases 57/74 and low declines 62/74, but high-chroma excess enrichment only 36/74 (depleted38/74), with mean ratio .998315 and near zero mean conditional X-S difference (-.349 pp). CA high-chroma enrichment 12/50, depletion38/50; pooled increase does not generalize to region equal-weight frequency increase (24/50, mean -.285 pp). CA middle-angle concentration is a different pattern from CV color redistribution. Frequency and conditional climate membership are different estimands. Broad overlap and frequency redistribution remain; preferential annual climate excess occupancy by high-chroma class not supported descriptively. Prior seasonal and availability analyses are distinct. No newly relaxed source eligibility, no observer adjustment or actual climate-defined hard novel classification, no independent invasion replicates, statistical significance or causal inference. No main/manuscript changes.
