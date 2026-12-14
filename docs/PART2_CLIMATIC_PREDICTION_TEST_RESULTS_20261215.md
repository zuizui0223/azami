# Part II: continuous climatic-prediction test — final aggregate result

## Outcome

Both species meet the prespecified climate-support, locality and numerical-comparison conditions after the numerical repair. Neither species establishes positive climate-added prediction in the native range. The weaker-prediction hypothesis is **not supported by this fixed test**. This is not an equivalence finding, a rejection of a general temporal-lag hypothesis, or evidence that all native climatic associations are absent.

| Species | Native skill | Introduced skill | Difference (percentage points) | Guarded 5th/95th limits (points) | Decision |
|---|---|---|---|---|---|
| Cirsium arvense | -0.589% | -0.834% | -0.245 | [-4.981, +4.482] | native_gain_not_established |
| Cirsium vulgare | -0.296% | -0.424% | -0.128 | [-4.415, +4.752] | native_gain_not_established |

Skill is `1 - climate-conditional loss / range-specific unconditional loss`. Negative skill indicates increased prediction loss, not a reversed phenotypic cline. Limits are approximate, conditional block-weighted bootstrap limits with a numerical guard; each endpoint is one-sided 95%, and the pair is a central 90% interval. All 399 replicates per species were defined.

## Data and fixed analysis

- All 161,089 source joint-valid records receive positive weights. Native / introduced counts are 45,875 / 40,577 for C. arvense and 30,560 / 44,077 for C. vulgare.
- No observer input, observer restriction, one-record-per-observer rule, or new geographic thinning.
- Three continuous photographic traits: chroma, image-referenced capitulum-axis orientation and PCA-rotated projected outline ratio. The joint trait vectors are retained rather than reduced to one trait's mean slope.
- Five original CHELSA axes: bio01, bio04, bio12, bio15 and rsds_mean. Climate-only logistic overlap weights define the comparison target. Feature-mean balance is not proof of identical joint climate densities.
- Three fixed folds from 327 physical 5-degree blocks; no physical block crosses training and evaluation. The primary learner uses the other two folds. The baseline is the unconditional joint trait distribution; the conditional learner uses the 512 nearest climates with boundary ties retained.
- Energy-score evaluation, 256 Monte Carlo pairs, an independent 256-pair numerical check and 399 shared block multipliers. The bootstrap holds target weights, scaling, neighborhoods and folds fixed. It is not an exact randomization test or a complete refit of every nuisance estimate.
- Prespecified smaller-training analysis changes both training quantity and geographic/climatic coverage. Native-to-introduced transfer can also be affected by marginal trait shifts. Neither supplement establishes reorganization or temporal recovery here.

## Numerical repair and replay disclosure

Initial run 49314458443 completed, but the C. arvense climate-only logistic fit reached its 3,000-iteration L-BFGS cap. Its result was preserved, not silently replaced.

The repair applies Newton-Cholesky only to an initially unconverged fit, with the same features, regularization and convex objective. In C. arvense the objective decreased from 0.07102565569828001 to 0.07102565247346217; the maximum absolute gradient fell from 2.0017155888257721e-7 to 1.170146853850054e-14 in two Newton iterations. No convergence warning remained. Scientific settings, core code, folds, random seeds and decision thresholds were unchanged.

C. vulgare received no additional solver refinement. Its rerun is **not bitwise identical** to the initial run, despite identical recorded dependency versions and scientific settings. Its L-BFGS iteration count changed from 1,893 to 1,935, and its native skill changed by about -0.00534 percentage points. Its weaker-prediction decision did not change. The cause of this between-run numerical difference cannot be identified from the retained aggregates. This nonidentity is recorded separately from the final run's passing prespecified independent-Monte-Carlo gate; no new pass threshold was selected from the replay difference.

## Validation and limits

The independent aggregate audit passed 13/13 checks: exact file allowlist, byte identities, cohort retention, original climate-source hashes, fixed settings and multipliers, nonoverlapping folds, score reconstruction, 798 bootstrap contrasts and guarded quantiles, numerical checks, and all decision gates. This audit does not reopen the protected records or reconstruct unexported per-draw Monte Carlo numerators, and it does not establish exact interval coverage.

The result describes predictive performance for the recorded photographic traits on the estimated common-climate target. It does not directly identify plasticity, genetic sorting, time since introduction, or temporal recovery. Photos are not a probability sample of biological individuals, and trait measurements need not be from the same capitulum.

## Frozen provenance

- [Original scientific design](PART2_CLIMATIC_PREDICTION_TEST_DESIGN_20261214.md), frozen at `fa554789c42ed83ea5305a0174b5afc2815039a6`.
- [Post-result numerical amendment](PART2_CLIMATIC_PREDICTION_NUMERICAL_REPAIR_20261215.md).
- [Final run 49320241159](https://github.com/zuizui0223/azami/actions/runs/49320241159), analysis commit `b66d80ce2d99fb68fc12562743602c718e691739`.
- Final artifact 16774681885, SHA-256 `3fac20aa8a57c5c1e51219fe090646c51e5fcef44802866e583db399c0856634`.
- Initial artifact 16768782533, SHA-256 `a5d5cb19cf6840b2edd86108778cc0b4f07b0e64a2c90008f08cd6775611085c`.
- Final runner SHA-256 `e1340f6d589e1573ab7f67d631b873ec51a8cfbe524e3f9bbf9cf36a8bd6a83c`; unchanged core SHA-256 `0dabdda9fef984cb59ecce26dcac952a58472512e3e64a867cdf9fc95503fbf0`.
- [Frozen runner](https://github.com/zuizui0223/azami/blob/b66d80ce2d99fb68fc12562743602c718e691739/analysis/v5/part2_climatic_prediction_test.py).

The prior regional mutual-information test remains a separate estimand and its original outcome is preserved. No region definitions, trait subsets or climate cutpoints were searched after this final result.
