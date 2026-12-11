# Annual record-only frequency–climate membership alignment — completed (2026-12-10 JST)

Author-directed frequency/probability continuation, no observation-month, observer weighting, new model or external species. Implementation 4bbbca7, workflow e7affa3; [run 48543852066](https://github.com/zuizui0223/azami/actions/runs/48543852066), job149142650196. All synthetic tests and empirical aggregate arithmetic passed. Source artifact 16398380906 SHA256 0124fc7c0a35a1ebbff28bc30c60d1e9ddf70597a293cba52f1dbf4538fb4538 and CRC verified. Exact161089 original records, 201 TDWG3 comparisons (124 introduced,77 native controls), 603 trait-region groups, no undefined conditional groups. Output artifact 16403912495, API digest sha256:236d56e2e6e099220eb0b204ed572ba76c0dc9721a181d9c694d54c798f3c4a7, successful empirical logs read; output archive not independently reopened. Historical source eligibility retained. Same records/regions as PR243/previous frequency analysis, not independent replication.

## Methods
For each trait (three native q20/q80 categories) and region, let d_t=p_target(t)-p_reference(t) and z_t=p_target(t|excess)-p_target(t|shared). Define A={t:d_t>1e-9}. Report sum of z_t for t in A, a signed difference in conditional probability of a category that increased overall. A is defined retrospectively from the same observations; descriptive arithmetic only. Both directions and all categories retained. Frequency TV = half sum |d_t|; excess/shared composition TV = half sum |z_t|. By Bayes, sign of z_t equals sign of P(excess|t)-P(excess), if both component masses and P(t) positive. Excess is a soft probability surplus, not historical novelty or colonization probability. Native controls compare held-out region to remaining native records. Same-record mathematical dependence and reference reuse preclude causal/statistical interpretation. No p values or new fit.

## Trait-region summaries
|Species|Comparison|Trait|N|A more frequent in excess/shared|Mean A excess minus shared (pp)|Mean frequency TV (%)|Mean excess/shared TV (%)|Spearman rho magnitude/magnitude|Spearman rho frequency TV/signed A contrast|
|---|---|---|---:|---|---:|---:|---:|---:|---:|
|CA|introduced|angle|50|22/28|-0.124|6.588|2.894|0.540|-0.045|
|CA|introduced|chroma|50|27/23|0.372|5.477|3.512|0.363|-0.164|
|CA|introduced|outline|50|23/27|-0.695|5.183|2.921|0.515|0.041|
|CA|native control|angle|40|24/16|0.959|5.088|3.347|0.495|0.050|
|CA|native control|chroma|40|25/15|0.159|4.849|3.273|0.300|-0.030|
|CA|native control|outline|40|17/23|-0.789|3.966|4.086|0.476|-0.141|
|CV|introduced|angle|74|27/47|-1.044|4.582|3.421|0.305|-0.043|
|CV|introduced|chroma|74|34/40|-0.523|9.335|3.430|-0.383|0.090|
|CV|introduced|outline|74|46/28|0.570|4.442|3.040|0.113|0.004|
|CV|native control|angle|37|16/21|0.708|4.498|3.263|0.335|0.032|
|CV|native control|chroma|37|14/23|-0.853|6.794|3.541|0.304|0.282|
|CV|native control|outline|37|19/18|0.262|3.454|2.759|0.441|-0.152|

## All category-specific directions
|Species|Comparison|Trait|Category|N|Increase + enriched|Increase + depleted|Decrease + enriched|Decrease + depleted|Ties/neutral (remaining)|Signed rho|
|---|---|---|---|---:|---:|---:|---:|---:|---:|---:|
|CA|introduced|angle|high|50|11|10|21|8|0|-0.211|
|CA|introduced|angle|low|50|5|3|21|20|1|0.108|
|CA|introduced|angle|middle|50|21|27|1|1|0|0.013|
|CA|introduced|chroma|high|50|5|19|7|19|0|-0.082|
|CA|introduced|chroma|low|50|6|8|20|16|0|-0.056|
|CA|introduced|chroma|middle|50|25|11|10|4|0|0.095|
|CA|introduced|outline|high|50|2|3|27|18|0|0.093|
|CA|introduced|outline|low|50|16|17|10|7|0|-0.292|
|CA|introduced|outline|middle|50|19|19|5|7|0|-0.100|
|CA|native control|angle|high|40|9|10|10|11|0|-0.045|
|CA|native control|angle|low|40|17|2|9|12|0|0.383|
|CA|native control|angle|middle|40|7|13|10|9|1|0.056|
|CA|native control|chroma|high|40|6|7|12|15|0|0.160|
|CA|native control|chroma|low|40|14|5|11|10|0|0.110|
|CA|native control|chroma|middle|40|13|11|7|9|0|0.080|
|CA|native control|outline|high|40|8|12|12|7|1|-0.107|
|CA|native control|outline|low|40|5|10|12|13|0|-0.086|
|CA|native control|outline|middle|40|13|10|9|8|0|-0.078|
|CV|introduced|angle|high|74|16|16|28|13|1|-0.200|
|CV|introduced|angle|low|74|18|23|17|16|0|-0.069|
|CV|introduced|angle|middle|74|16|21|21|16|0|-0.148|
|CV|introduced|chroma|high|74|28|29|8|9|0|0.085|
|CV|introduced|chroma|low|74|5|7|36|26|0|-0.036|
|CV|introduced|chroma|middle|74|14|19|18|23|0|-0.064|
|CV|introduced|outline|high|74|17|16|16|25|0|0.161|
|CV|introduced|outline|low|74|31|10|18|14|1|0.195|
|CV|introduced|outline|middle|74|19|17|12|26|0|0.045|
|CV|native control|angle|high|37|7|4|15|10|1|-0.049|
|CV|native control|angle|low|37|9|14|7|6|1|0.066|
|CV|native control|angle|middle|37|12|10|7|8|0|0.045|
|CV|native control|chroma|high|37|8|12|9|8|0|0.017|
|CV|native control|chroma|low|37|8|7|15|7|0|-0.119|
|CV|native control|chroma|middle|37|8|12|10|7|0|-0.228|
|CV|native control|outline|high|37|12|9|4|12|0|0.187|
|CV|native control|outline|low|37|6|11|9|9|2|-0.213|
|CV|native control|outline|middle|37|6|10|12|9|0|-0.203|

CV high chroma increases in 57/74 regions, but 28 enriched vs 29 depleted in excess among those57. CA middle angle increases in48/50, 21 enriched vs27 depleted among those48. Increased color categories in CV more frequent in excess in34/74 and less in40/74; average frequency TV9.335%, within-target excess/shared color TV3.430%, and these magnitude measures correlate negatively rho=-.383 (native controls +.304). Do not generalize negative association to all traits or infer causal decoupling; five of six introduced species/trait magnitude correlations are positive. Signed alignment is weak across all six introduced species/trait combinations, rho -.164 to+.090. CV low chroma declines62/74, but among those62 is more frequent in excess36 and less26. Thus strong broad frequency changes need not correspond to preferential annual excess membership; not absence of local associations or biological selection. PR246 separate same-cohort participation result and PR250 four-mixture breadth decomposition are complementary, not independent datasets. No main/manuscript changes, no new raw data fit.
