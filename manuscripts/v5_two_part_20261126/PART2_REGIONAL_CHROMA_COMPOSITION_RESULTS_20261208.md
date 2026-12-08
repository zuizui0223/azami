# Regional chroma variance and composition audit (2026-12-08)

## Executed aggregate-only check
Reopened successful full raw sequence artifact 16076654347 (run 47861331062, SHA256 6d5418c2c3d178f41b018b6251fbe401c8173a7cfb632120ccab35e6f6eb9ba4 exactly matched; ZIP CRC passed). Ran the new offline script `analysis/v5/audit_part2_regional_chroma.py` (commit 6da9bc36f7fc05de4f5a59cf30943a15f8cdedb5) on the downloaded local_profiles.csv. All 30 regional rows, 12 standardized summaries and 12 decomposition rows produced; exact additive identities and sum-to-zero across frequency categories checked. No access to protected raw records, no refit, no new p-values, no new confidence intervals.

Retain original all_local cohort (same-destination nearest opposite climate class <=100 km plus shared stratum support). Reuse prior gate of >=20 observations and >=3 distinct spatial blocks in EACH climate class. For both raw_core95 and raw_density_surplus, the supported regions are other North America and North American prairie proxy for CA, and other North America, Australia window, southern Africa for CV. These broad windows are not independent introductions; group compositions differ between species. Southern South America is excluded from this comparison for sparse spatial replication, not because of its color outcome. No old/geographic core95 region-specific summaries at the same resolution/weight in this source. Weight modes within each destination are the original raw record, observer-balanced and inverse-density profiles (not the equal-cell geographic target of the controlled aggregate analysis).

## 1. Regional chroma dispersion
CV ratios of novel/analogous chroma SD, raw-core95:
| Region | Analogous/novel records | Spatial blocks per class | Records | Observer | Density |
|---|---:|---:|---:|---:|---:|
| Other North America | 7278/5069 | 9/9 | .9404 | .934 | .857 |
| Australia | 455/112 | 4/4 | .8864 | .849 | .924 |
| Southern Africa | 914/595 | 3/3 | .9548 | .972 | .897 |
All 9 SD ratios below 1; not nine independent tests. Record-weighted within-destination mean C* changes are -.030, +.768, -1.385 respectively. Reduction in dispersion does not imply higher mean chroma.

To standardize broad destination composition without changing individual regional profiles, mix them with the same equal destination weights in both classes. Mean difference is the difference of equally averaged regional means. Within variance is average regional variance, between variance is variance of regional means, total variance is their sum; report ratios novel/analogous. This is a different geographic standardization from B (equal occupied cells).

| Species / definition | Weight | Analogous / novel records | Equal-destination middle frequency change (pp) | Equal-destination mean C* change | Within variance ratio | Total variance ratio |
|---|---|---:|---:|---:|---:|---:|
| CA core95 | record | 6183/6327 | -3.0725 | -1.1107 | .96164 | .95915 |
| CA core95 | observer | 6183/6327 | +2.5983 | -.3751 | .80264 | .79676 |
| CA core95 | density | 6183/6327 | +6.8095 | +.1045 | .73178 | .73502 |
| CA surplus | record | 6423/12882 | -.8884 | +.1639 | .92757 | .92822 |
| CA surplus | observer | 6423/12882 | -2.2917 | -.3976 | .87558 | .87874 |
| CA surplus | density | 6423/12882 | +5.5962 | +.2914 | .92059 | .92056 |
| CV core95 | record | 8647/5776 | +5.0946 | -.2155 | .86158 | .86409 |
| CV core95 | observer | 8647/5776 | +3.1795 | +.7652 | .84464 | .85141 |
| CV core95 | density | 8647/5776 | +9.0050 | -.3115 | .78838 | .77940 |
| CV surplus | record | 7664/16758 | -.8500 | -.6796 | 1.03571 | 1.04189 |
| CV surplus | observer | 7664/16758 | +1.5799 | -.6406 | .99544 | .99836 |
| CV surplus | density | 7664/16758 | +1.0512 | +.8779 | 1.04664 | 1.03710 |

Under CV core95, leave out each of the three regions in turn, keep equal weighting among remaining two: middle frequency differences remain positive (records +3.590 to +6.162 pp; observer +1.949 to +4.207; density +6.256 to +10.422). These ranges are deletion diagnostics, not confidence intervals. Alternative surplus: record middle difference -.850 pp, leave-one-region range -2.407 to +.144; density -.555 to +2.807. CV narrowing is definition-dependent despite within-destination consistency in core95. CA equal-destination variance ratios also below 1, but marginal middle frequency responses differ in sign and regions are mostly North America; do not claim that variance reduction uniquely distinguishes species or that CA consistently shifts toward high chroma.

## 2. Exact decomposition of composition vs within-destination change
For the RECORD-weighted profiles only, let w0_r and w1_r be region proportions calculated from the retained cohort's class-specific record counts and p0_r/p1_r be the same regional trait-category frequency. Delta pooled = sum(((w1+w0)/2)*(p1-p0)) + sum((w1-w0)*((p1+p0)/2)). This is the symmetric Kitagawa decomposition, an algebraic description, not a causal adjustment or independent inferential test. Cannot compute raw observer/density pooled decomposition from counts because weighted masses are unavailable; use equal-region summaries instead.

CV core95:
| Chroma category | Pooled change (pp) | Within-region change | Regional composition change |
|---|---:|---:|---:|
| Low | -1.789081 | -1.950374 | +.161292 |
| Middle | +2.991707 | +3.276448 | -.284742 |
| High | -1.202625 | -1.326074 | +.123449 |

The middle increase is accounted for by within-region frequency differences under this decomposition, and the between-region record mixture slightly offsets it. This rules out an explanation based solely on changing proportions of these retained broad destinations; cannot rule out within-destination location, photographer, phenology, source population, climate composition or phenotype detection effects. It does not reproduce the pooled whole-range numbers because sparse regions are excluded. CV surplus middle decrease -4.403350 pp = -2.289197 within-region -2.114152 composition; this explicitly limits the claim. CA core95 middle -1.078187 = -.959498 within -.118689 mixture; CA surplus -.860485 = -.853312 within -.007173 mixture.

## Interpretation and unresolved gate
Strongest result remains extensive shared phenotype repertoire. The CV central representation pattern under core95 gains descriptive support from narrower chroma distributions within multiple destinations, independent of changes in the proportions of those three broad destinations. It is NOT independent validation: same cross-sectional data and alternative climate definition is inconsistent. Neither stabilizing selection nor directional selection established; no fitness data, founder or genetic labels. A variance ratio below 1 can arise without stabilizing selection; equally, a negative conditional curvature or increased central fraction alone is not proof of selection. Keep the post-result geography-weighted diagnostic separate from original record-weighted null tests. Weighted curve bootstrap remains unexecuted because its workflow registration was blocked; no workaround of safety restriction and no claim of new uncertainty. Original manuscript, poster, main untouched.
