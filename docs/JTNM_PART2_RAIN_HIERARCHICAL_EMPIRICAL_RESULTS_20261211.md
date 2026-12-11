# Part II — continuous rainfall interaction: empirical completion (2026-12-11)

## Execution and provenance

Author-approved job-only draft-release access correction da46fbf restored the original authenticated input. The empirical workflow at abfd300f52923d61d6156660694e5394f5a6e43d, run [48705898034](https://github.com/zuizui0223/azami/actions/runs/48705898034), job 149717141430, completed successfully. Both encrypted source SHA checks, authority ZIP, canonical input checksum, original cohort selector, pinned solver/adapter/reference checks and private cleanup passed. Actual canonical cohort 161,089; archived moment replay maximum error 3.5572380820173907e-14. CA native 45,875, introduced 40,577; CV native 30,560, introduced 44,077. No reweighting, outcome-dependent selection or replacement cohort.

Actual aggregate artifact 16483696770 downloaded and independently inspected: 47,270 bytes; SHA256 4f7a75631226b854b9648959027c94e32b3de416e697f39de1f99b09272f7bb8 matches GitHub; one member posterior.json, CRC passes. COMPLETE_MODEL_CONDITIONAL, empirical_fit=true, aggregate_only=true. All 6 species/trait endpoints and five prespecified settings present: independent geographic blocks at prior scales 0.5,1,2 and fixed 1000/2000-km block correlations at prior scale 1. Original likelihood, priors, source gates and numerical model unchanged.

## Primary interaction posterior (rho=0, prior scale=1)

Coefficients are on the native population SD scale for climate and response. CA = Cirsium arvense; CV = Cirsium vulgare. Equal-tailed 95% marginal credible intervals, not familywise significance tests.

| Species / trait | Native median | Introduced median | Introduced minus native median | Difference 95% CrI |
|---|---:|---:|---:|---|
| CA chroma | -0.008946 | +0.010379 | +0.019323 | [0.010233,0.028310] |
| CA angle | +0.00485 | +0.00241 | -0.00244 | [-0.01131,0.00652] |
| CA outline | +0.00153 | -0.00667 | -0.00820 | [-0.01663,0.00015] |
| CV chroma | -0.01203 | -0.00285 | +0.00918 | [-0.00443,0.02279] |
| CV angle | +0.00375 | +0.00705 | +0.00331 | [-0.00999,0.01660] |
| CV outline | +0.01055 | -0.00443 | -0.01497 | [-0.02788,-0.00202] |

CA chroma native interaction negative, introduced positive, and direct range difference positive in all five specifications (all respective 95% CrIs exclude zero). Difference median +0.018441 to +0.019329; P(difference>0)=0.9999601–0.9999819. CV outline direct difference negative in all five (median -0.014978 to -0.014889; P(difference<0)=0.98791–0.98827), but native CV outline alone remains unresolved. CA outline introduced negative and CV angle introduced positive in all five, without established direct range differences. No other range-difference CrI excludes zero in any setting. Absolute effects small. Cross-species comparisons are descriptive, not a formal species interaction.

## Focal CV chroma hypothesis: not supported

At native mean BIO15 (25.4452), the two fixed annual rainfall quantiles are approximately 626.8 and 966.0 mm (native q20/q80). Local slope of chroma with respect to standardized BIO15, at fixed other predictors:

| Rainfall | Native slope [95% CrI] | Introduced slope [95% CrI] | Direct range difference [95% CrI] |
|---|---|---|---|
| 626.8 mm | +0.008231 [-0.011314,0.027776] | -0.023934 [-0.040150,-0.007682] | -0.032162 [-0.057553,-0.006754] |
| 966.0 mm | -0.004725 [-0.023208,0.013758] | -0.027007 [-0.042407,-0.011542] | -0.022277 [-0.046329,0.001802] |

Across supported locations and all five sensitivity settings, introduced CV chroma slopes negative with 95% CrI excluding zero in 25/25 rows; native negative 2/25, positive 0/25; direct difference negative 10/25, positive 0/25. One of six fixed climate locations (low BIO12, low BIO15) fails the two-arm local support gate; not used in this summary. At both-supported pairs of rainfall quantiles, P(positive low-rain slope AND negative high-rain slope) is 0.001667–0.003067 introduced and 0.2731–0.4922 native across settings. The CV chroma interaction itself and its range difference remain unresolved. Do not promote the earlier exploratory dry/wet categorical crossover to a supported continuous reversal.

CA chroma interaction reversal is a distinct result: slopes at mean seasonality change from +0.028408 (low rainfall 599 mm) / +0.018364 (high rainfall 900 mm) native to +0.004843 / +0.016520 introduced. The two introduced slope intervals include zero. A change in cross-derivative does not imply the slope itself reverses sign.

## Interpretation and relation to other Part II evidence

The direct conditional niche results in v0.3 describe occupied climate breadth within observed phenotype classes, whereas this model tests conditional trait means. The combination supports distinguishing broad climatic occupancy of existing observed phenotype states from changes in the conditional distribution of traits. It does not establish selection, adaptation, genotype composition, plasticity, source ancestry, physiological tolerance or the causal explanation for CV high-chroma enrichment. The fitted model uses block random intercepts, not observer effects, shared residual variance and local two-dimensional support, not exact five-dimensional climate matching. Counts and repeated specifications are not independent replications. Credible intervals are model-conditional; no new outcome search or multiplicity-adjusted family claim. Earlier continuous/binned results and their adverse support checks remain preserved.

## Independent aggregate audit and small numerical caveat

All 90 interaction summaries, 540 local derivative summaries (495 supported), 180 joint reversal summaries and 30 model specifications checked for completeness. Posterior quantiles ordered; sign probabilities complementary (max error 0); Monte Carlo SE identities at 30,000 draws exact. Maximum quadrature sensitivity 1.0215900125842836e-7, maximum variance-ratio boundary mass 0.0002950023413182667. Strict probability-range check found 256 of 630 auxiliary P(coefficient>0.1) entries slightly negative, minimum -2.720335068318036e-11, due to subtracting a mixture CDF from one with finite-precision normalization. These are numerical near-zero artifacts, not meaningful negative probabilities; probability checks pass with 1e-9 tolerance. The original archive is preserved unchanged. Future numerical maintenance should use a weighted Student-t survival function and explicitly normalized weights; no scientific refit or correction of original stored values performed here. Conclusions above use medians, intervals and sign probabilities, not the affected auxiliary probabilities. Original aggregate inspected, not an independent raw-data refit. No new source access, permission change, Part I, main or manuscript edits in this audit.
