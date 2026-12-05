# Fixed dry-season bridge, 2026-12-05
Post-result exploratory follow-up; no changes to V14.3, main, or previous correction families.
## Evidence before new outcomes
12/03 common-cohort Part I already tested WorldClim dry-quarter precipitation:
chroma direct beta +.066378/+.043814 (1/5 degrees), both pointwise intervals include zero.
BIO15 coefficient did not attenuate. 12/05 original-pair climate profile: CA dry-quarter mean
difference +14.9667 mm; CV -9.1233 mm, both descriptive intervals include zero.
Low-chroma quintile proportions decreased in both species. No uniform drying mechanism.
## Primary test and sensitivity
Reuse the verified WorldClim v2.1 1970–2000 10 arc-minute precipitation ZIP (fixed prior SHA).
Driest consecutive 3-month total (WorldClim BIO17 equivalent) is primary; driest month
(BIO14 equivalent) is the one sensitivity. These are NOT the same-resolution CHELSA
BIO17/BIO14 1981–2010 rasters. WorldClim annual sum controls product differences.
Part I: replay 30 original coefficients, reuse same prior common cohort and rarefaction;
add dry-month term to original annual + BIO15 + BIO1 + BIO4 + RSDS model, preserving
dry-quarter result and all earlier estimates. Taxon bootstrap pointwise exploratory.
Part II: replay exact original native-defined low-chroma quintiles, native core95 labels
and geographic matching (CA 30 pairs / 9 regions, CV 146 / 14), joint-bin support and
frozen marginal frequency gates. Original representative cell coordinates, same as prior
climate profile. For each species, y = 100*(novel minus analogous low-tail fraction).
OLS with intercept; same five baseline climate differences as Part I (WorldClim annual,
CHELSA BIO15/BIO1/BIO4/RSDS), then add either dry-quarter difference or dry-month difference
separately. Fixed units 500 mm annual, 20 BIO15 units, 50 mm dry-quarter, 10 mm dry-month.
If drought explains deficit, dry precipitation slope should be positive. Other coefficients
are descriptive, not additional testing families. Same complete pairs for all three models.
3999 region-cluster resamples; report pointwise and Bonferroni-4 percentile intervals for
the four focal slopes; suppress intervals if fewer than 3800 valid draws. No p-value search.
Leave-one-region-out OLS with intercept-only and annual-five-axis comparators; min training
20 pairs/7 regions; full fit >=25 pairs/8 regions; report coverage; no full skill if incomplete.
Compare mean squared error with pair- and region-equal weights. No tuning or rematching.
Positive incremental skill plus expected coefficient direction would motivate a mechanism
candidate, not establish mediation, selection or heritable change. Null or unstable
estimates retained. End this precipitation-only bridge after the fixed sensitivity; do
not chase other thresholds/models. Part I and II are distinct estimands, no coefficient
transfer. Only aggregates uploaded, no original records, coordinates, or keys.
