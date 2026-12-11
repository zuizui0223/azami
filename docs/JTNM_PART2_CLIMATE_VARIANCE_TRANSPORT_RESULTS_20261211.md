# Part II — can climatic redistribution alone explain the increase in climate-associated chroma variation?
2026-12-11. Completed retrospective aggregate moment analysis after e9995ed8 and design b5b7628b. This is a fixed-coefficient model comparison, not a new empirical fit, causal decomposition, partial R², or a test of population evolution. No original-source restoration, permissions change, Part I/main/manuscript edits.

## Source and verification
Original PR232 joint climate moments: CA artifact16376305059 SHA256 4db5f592efdb0585b29d6af2ebcd67e16c0dbfb6e88ff9c279336a16c50f36b7; CV16374439556 2d9d11a2a55489101e7d88cf6dd3eb2be0005c18b117955afa49c1af71960228.
PR237 original coefficients/scales: CA16377712153 028695e2a218ee4919f1f97e3af80b53b7097c1ccb3f8e0a505ac136d63fbe22; CV16378745203 b1b7a9c746f459e5674db923daa6841a51bf7600040087da249a52f45cad5863.
PR239 original fitted component moments: CA16379189710 3ee0c1ba14558c0ba052a07154479b4769be918ce3e59559e364d9cba41b4f2a, CV16379953934 d04e161db0f6e6f05091dfb035dc17138e3e63f176987654cdb9ac9cb4c5bcb0.
All six actual ZIPs verified, 38 CRCs pass. Exact original modules at PR232 4364f760, PR235 9c25477f, PR237 7017db32 and PR239 bb875f90 inspected. Both PR232 and PR239 use range-specific normalized record/observer weights (PR237 training weight rescaling cancels in PR239 variance normalization). Same 161089 joint observations; original counts retained. Climate mean contrasts on the S1 scale replay 3.07046e-15, fitted coefficients 2.74669e-13. Eight compatible moment systems. No raw covariance recovered or guessed.
Executed local audit.py SHA256 b16f2e789b4f20cec79ae326a7e6f469f916fcde4f467e2d2aab5db2bc1c3674. Synthetic known analytic extrema and random covariance checks pass. All72 swapped bounds/36 decomposition rows/8 support rows and certificates, repeat outputs byte-identical. Independent serialized certificate check: 72 rows, max identity error 7.03686e-15, minimum primal or dual eigenvalue 1.27666e-12. Numerical optimizer statuses do not certify optimality (primal success 44/72 upper,36/72 lower; dual62/72 upper,58/72 lower); verified feasible moment witnesses and outward PSD dual certificates used instead. Maximum gaps over all endpoints .0045493 lower and .0393089 upper, so not all bounds are sharp. The principal CV introduced-climate/chroma combined upper gaps are <3.1e-7 (record) and <1e-8 (observer). Full reproducibility ZIP jtnm-part2-climate-variance-transport.zip SHA256 291390732fa2748e026482ad495c6964bdaf0a60091f1595c9600ffb21a57d5f, eight members, CRC checked. Exact executed code/tables/certificates provided in chat bundle, not uploaded as executable repository files in this commit.

## Estimand and bounds
X=(annual climatological means, observation-month deviations) on original six-axis S1 standardized scale (precipitation, radiation, previous-month Tmax each). C_r is its covariance in contemporary range r. For trait-specific coefficient vector beta_s, V_rs=beta_s' C_r beta_s, optionally zeroing annual or seasonal coefficients for component-specific contrasts. NN and II known exactly from PR239; NI and IN bounded from archives. Per-range PR239 annual/deviation variances and covariance for three traits yield three known 2x2 covariance blocks of projected predictors. Whitening each block gives known identity blocks of a 6x6 PSD matrix K. PR232 annual and observed-month climate trace on its own scale adds two linear equality constraints after exact unit conversion. Use analytic triangle bounds and numerical dual outer certificates: for objective tr(QK), A_j constraints and b_j known moments, any sum y_j A_j-Q PSD gives tr(QK)<=sum y_j b_j. Explicit outward slack along trace(K)=6 ensures verified PSD. Negative objective bounds the lower endpoint. These are deterministic bounds over the relaxed second-moment constraints, not sampling intervals, and real climate distributions may have additional restrictions. 
Native-first decomposition: V_II-V_NN=(V_IN-V_NN)+(V_II-V_IN). Symmetric coefficient contribution = ((V_NI-V_NN)+(V_II-V_IN))/2; symmetric climate contribution is its complement. Both unknown swaps belong to separate covariance systems. Signed components can exceed net change or be negative. No causal identification.

## Primary CV chroma — combined annual and seasonal components
| Weight | V_NN | V_II | V_IN conservative outer interval | V_II - V_IN | symmetric coefficient contribution |
|---|---:|---:|---|---|---|
| record | .024283 | .217160 | [.017280,.068405] | [.148755,.199880] | [.070416,.241371] |
| observer | .006093 | .153026 | [.000753,.026812] | [.126213,.152273] | [.060206,.238245] |
Units squared common S1 trait SD. Divide by target observed chroma variance (record1.902102, observer1.989807): actual target11.4168%/7.6905%, native coefficients in target climate .9085–3.5963%/.0378–1.3475%. The archive-compatible upper bounds exclude the actual fitted target variability in both weights. In the native-first ordering, coefficient contrast accounts algebraically for at least77.12%/85.90% of the positive net increase in the fitted climate variance. Under the symmetric ordering lower shares are36.51%/40.98%, both positive, so importance of coefficient differences robust descriptively but dominance is not ordering-invariant. Do not report these as percentages of observed variance explained by a causal shift.
Separate annual and seasonal target-coefficient contrasts:
| Weight | annual V_II-V_IN | seasonal V_II-V_IN |
|---|---|---|
| record | [.042084,.045783] | [.097278,.104058] |
| observer | [.022683,.030843] | [.079977,.096357] |
Both positive, with larger absolute seasonal contrast in these fitted components. Annual+seasonal covariance prevents treating component shares as additive. No particular climate axis can be identified as the cause by these bounds.

## All combined three-trait coefficient contrasts (target climate)
| Species | trait | record interval | observer interval |
|---|---|---|---|
| CA | chroma | [-.065470,.009351] | [-.070212,.009905] |
| CA | angle | [-.056098,.016120] | [.002627,.016908] |
| CA | outline | [-.016285,.004135] | [-.115081,.005336] |
| CV | chroma | [.148755,.199880] | [.126213,.152273] |
| CV | angle | [-.027046,.009202] | [-.084074,.012552] |
| CV | outline | [-.021321,.006013] | [-.037827,.004370] |
Only CV chroma has positive combined coefficient contrast under both weights. Preserve other outcomes: annual CA angle positive and CV angle negative under both weights; symmetric annual CA outline negative/CV outline positive, symmetric seasonal CV outline negative. No species interaction or uncertainty-controlled trait comparison. All 36 decomposition results retained.

## Ecological interpretation and stopping point
The prior PR239 fitted variance result cannot be interpreted as stronger climate sensitivity just from a larger component. This audit shows that the observed changes in predictor dispersion, at the fixed estimated native coefficients, are insufficient to reproduce the CV target climate-associated chroma variability. This is a stronger descriptive distinction between the climate distribution and the estimated trait–climate mapping. It does not demonstrate that true biological coefficients differ: original individual direct CV chroma range coefficient contrasts were uncertain, estimation covariance is not propagated, space/calendar components may differ, and source composition, unmeasured predictors, photos, stage and model misspecification remain. It explains the fitted variance contrast, NOT why the mean chroma is higher or why the species occupies new climates. Part II's main finding stays phenotype-conditioned geographic climatic redistribution; temporal associations and CV chroma provide complementary evidence. No exact original S2 continuous BIO12×BIO15 interaction fit; no change to its access restriction. Keep the distinction between measured associations and adaptive response. 
