# Dry-season bridge: completed decision (2026-12-05)

**Decision: the proposed common dry-season precipitation explanation is not supported by these fixed models. Close the precipitation-only bridge; preserve V14.3 and its original inference families.** Lack of support is not evidence of equivalence, no climate effect, or a difference between species. This is a post-result observational diagnostic, not independent confirmation or a test of genetic selection.

## Provenance and aggregate audit

[Run 47479676568](https://github.com/zuizui0223/azami/actions/runs/47479676568), analysis commit `15efafe8daf4bc46d0cf76e9296a0bdf15785edc`: both original-source jobs completed successfully. Original encrypted input restoration and all replay gates passed.

- Part I artifact 15914994858 (20,003 bytes), SHA256 `73b03d134f99ad239866d532e11062ebbfc024c92ed4073ffd7885f62bdcc821`.
- Part II artifact 15916130071 (6,358 bytes), SHA256 `a6edbf70b521857dae69937c85088badc6c19e61266181ea699823e3ebaa2f18`.

Both downloaded ZIP hashes match Actions metadata and CRCs passed. Independent local aggregate checks: 258 Part I coefficient rows, 54 paired fit contrasts, 40 Part II coefficients, eight prediction rows, 50 group profiles, ten climate contrasts and two original tail gates; keys unique. Compared all 30 full original within-pair coefficients and both interval bounds with frozen source CSV (max absolute error 4.996e-16). The six BIO15 coefficient-change arithmetic checks had max error 9.714e-17. Original frequencies, pair counts, climate differences, nested percentile intervals, CV coverage, MSE and skill arithmetic passed. This is an independent aggregate audit, not a local raw-record refit. The branch audit implementation `v143_dryseason_bridge_audit.py` was not invoked locally as a standalone command; equivalent core checks were independently performed on the downloaded ZIPs. Keep original ZIPs outside expiring artifacts.

## Part I — same-cohort precipitation proxies

Full 157822 records / 242 taxa; common support 157821 / 242; eligible 1-degree 63 taxa, 7117 cells, 153842 records; 5-degree 31 taxa, 814 cells, 132997 records. Same 24 draws and taxon-pair support. WorldClim 2.1 monthly 1970–2000 10 arc-minute precipitation; CHELSA BIO15 and other original climate axes 1981–2010. Dry-quarter minimum cyclic three-month sum and dry-month minimum monthly total are WorldClim BIO17/BIO14 equivalents, not newly extracted CHELSA layers. Pointwise exploratory taxon-bootstrap intervals.

| Grain | BIO15 base beta [95%] | Added dry term | BIO15 adjusted beta [95%] | Direct dry term beta [95%] | BIO15 change [95%] |
|---|---|---|---|---|---|
| 1° | .204881 [.065776,.345772] | quarter | .239127 [.021097,.427867] | .066378 [-.128688,.249227] | .034247 [-.074404,.123274] |
| 1° | same | month | .228872 [.023816,.406058] | .043657 [-.109849,.181137] | .023991 [-.061507,.090847] |
| 5° | .228456 [.037590,.375864] | quarter | .248984 [-.209773,.449389] | .043814 [-.463598,.277564] | .020528 [-.297156,.099663] |
| 5° | same | month | .245248 [-.131333,.431725] | .034714 [-.326711,.220603] | .016792 [-.218990,.086906] |

Direct precipitation slopes all include zero and have positive, not hypothesized negative, point estimates for chroma. BIO15 estimates do not attenuate, but change intervals all include zero; 5-degree adjusted BIO15 intervals also include zero. Do not claim an independently significant effect at both grains after adjustment, or prove the effect is independent of drought. No uniform simple dry-season explanation.

## Part II — fixed original low-tail comparison

| Species | pairs / regions | original analogous → novel low-tail | mean dry-quarter delta mm [95%] | mean dry-month delta mm [95%] |
|---|---|---|---|---|
| C. arvense | 30 / 9 | .184361 → .113461 | +14.9667 [-20.5434,29.2486] | +5.2667 [-6.4750,11.0985] |
| C. vulgare | 146 / 14 | .202579 → .108681 | -9.1233 [-21.4150,17.6033] | -3.5342 [-7.3431,4.2070] |

Both species lose low-tail mass despite opposite dry-precipitation point-estimate changes. Climate intervals include zero; this is not proof of opposite environmental treatments.

Fixed OLS response: low-tail percentage-point difference (novel minus analogous). Baseline WorldClim annual rain + CHELSA BIO15, BIO1, BIO4, RSDS pair differences. One additional dry predictor at a time. Positive dry slope would be consistent with proposed dry-related low-tail depletion. 3999 regional bootstrap draws, four focal contrasts, Bonferroni-4 98.75% individual percentile intervals (approximate familywise control).

| Species | dry predictor / unit | beta pp | pointwise 95% | Bonferroni-4 interval | valid draws |
|---|---|---:|---|---|---:|
| C. arvense | quarter / 50 mm | -4.691868 | [-244.486842,11.772169] | [-304.628703,16.484943] | 3868 |
| C. arvense | month / 10 mm | -3.476535 | [-134.857032,14.834542] | [-316.293402,69.533181] | 3868 |
| C. vulgare | quarter / 50 mm | +2.990770 | [-8.322290,15.278137] | [-16.261226,19.858000] | 3999 |
| C. vulgare | month / 10 mm | +2.302965 | [-2.537979,8.008041] | [-6.018530,12.341604] | 3999 |

Zero of four focal intervals exclude zero. CA intervals are extremely unstable; OLS slope intervals need not be bounded by 100 pp. No direct species-contrast test was performed.

### Leave-one-region-out prediction

CA: all four models predict only 19/30 pairs, 8/9 regions. Fixed minimum training support fails in one fold; complete skill is unavailable, not zero. Do not relax the gate.
CV: all 146 pairs and 14 regions predicted. MSE in squared percentage points; skill = 1 - model MSE / intercept-only MSE.

| Model | pair-equal MSE | region-equal MSE | pair-equal skill | region-equal skill |
|---|---:|---:|---:|---:|
| intercept | 810.860376 | 624.077239 | 0 | 0 |
| five-axis baseline | 960.398702 | 789.645948 | -.184419 | -.265302 |
| + dry-quarter | 969.212581 | 814.078018 | -.195289 | -.304451 |
| + dry-month | 953.359662 | 813.529701 | -.175738 | -.303572 |

Dry quarter worsens both losses relative to annual baseline. Dry month marginally improves pair-weighted MSE by 7.039040 but worsens equal-region MSE by 23.883752. No model beats intercept. All four focal direction+interval+prediction gates fail; for CA the complete prediction requirement cannot be evaluated.

## Manuscript decision

Retain Result 2 as climate-associated geographical structure and Result 4 as observed redistribution within contemporary introduced climatic contexts. Present the direct dry-season bridge in SI as a limit of cross-scale interpretation. An observational trait–environment association cannot be transported as an established fitness gradient; we did not establish a shared mechanism or show that processes are necessarily different. Do not equate low-tail frequencies with genotypic change, and do not interpret the comparison as a longitudinal change. Native-space sharing remains descriptive.

Suggested Discussion: "Although low-chroma phenotypes were less frequent in novel climatic contexts in both focal species, dry-season precipitation did not consistently account for the difference. Adding driest-quarter or driest-month precipitation did not attenuate the point estimates of the native-range seasonality–chroma association, and the corresponding within-introduced frequency models yielded uncertain slopes and no complete held-out prediction improvement over the intercept-only reference in C. vulgare. Thus, the macroecological association motivates, but does not establish, a common mechanism of phenotypic redistribution in introduced climates."

Limitations: monthly normals rather than actual flowering-stage water deficit; mixed products/periods/resolution; representative cell coordinates in Part II versus record-level sampling in Part I; small CA sample, spatial dependence beyond blocks, photographic colour measurement, source population composition and plasticity. No new variable search, rematching, significance fishing, main-branch modification, manuscript binary change, source-record export or publication.
