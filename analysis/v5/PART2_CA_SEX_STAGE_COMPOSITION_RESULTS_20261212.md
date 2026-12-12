# Part II: CA angle contraction and sex/stage composition (2026-12-12)

## Scope
Actual aggregate PR279 artifact 16601555230 SHA256 1a4ba752c033bf46eb8f139a2a63a58aab26e484227cfb2e39c059325672d9a8 (9 CRCs pass) and PR257 artifact 16418586322 SHA256 9a95613b71447066cd4b6d723ab38153792ad95f71601b2d7af3262995c70ed3 (5 CRCs pass) reopened locally. All 36 CA exterior/core conditions and all 84 CA count/calendar contrast rows, not selected by outcome. Executed audit.py (synthetic and reconstruction checks); 120 bounds and 12 cross-region direction checks. Initial expected count 64 for PR257 corrected to actual 84; no change in selection. No original raw access, new regression, or significance test. Results CSV SHA256 0fa5c99df9afbce303f7cf0b8d1fb77c7a907fe4f204f6bf899b20b7d8e8d642; common_binary_direction.csv SHA256 6b98f07266800e8b74bb791fc361d14ad123726089325570a6d88f6b16d346b4. Executed local companion ZIP SHA256 5710a62f0758ed16bf2eb5f44765daea97a6342cab18e1d42aaea6e2a08924eb.

## Result
Primary 500 km / 95% native occupied-climate HDR / record weight, exterior minus core:

|Region|Low angle pp|Middle pp|High pp|Variance change|Binary composition shift lower bound pp|
|---|---:|---:|---:|---:|---:|
|North America|-0.0586|+0.9837|-0.9251|-0.00503|1.1645|
|New Zealand|-3.9855|+5.5255|-1.5400|-0.12558|6.4801|
|Australia|+3.0965|+1.7566|-4.8531|-0.14690|12.1963|

All 12 scale/weight/HDR sets show positive middle contrasts in all three components and mixed signs of low-angle contrasts. Under shared invariant binary class distributions a,b, every difference equals (q_ext-q_core)*(b-a); positive middle change fixes the same sign of the multiplier across regions, so the low-angle change cannot differ in sign. The common invariant binary composition-only model is algebraically incompatible with the observed point summaries in 12/12 sets. Not statistical rejection, independent biological replication, or exclusion of varying sex-specific phenotypes or developmental stages.

Total variation of arbitrary class proportions must be at least category TV if class-conditional distributions remain unchanged within a contrast. Binary class category-only sharp minimum is 1/(tmax-tmin), where p+t(q-p) intersects the simplex. This is not a bound on all continuous moments, a CI, or an estimated sex ratio. PR279 arbitrary TV 0.963–8.061 pp; binary 1.143–13.868 pp. PR257 arbitrary TV 1.657–5.642 pp; binary 2.222–6.351 pp. Europe vs North America joint photo/usable-head count/month matched: middle +4.778/+4.916 pp, variance -0.130571/-0.119673, binary minimum 5.393/5.555 pp (observer/record). If class-specific middle probability differs by 20 pp, class representation must differ by 23.888/24.582 pp to explain the middle difference alone. No actual sex ratio measured.

## Biological next gate
Lloyd & Myall (1976) doi:10.1093/oxfordjournals.aob.a085102 documents near-dioecy; Tiley (2010) doi:10.1111/j.1365-2745.2010.01678.x describes sex-dependent floret morphology and bending of mature male heads. Michalska-Hejduk & Andrzejewski (2007) doi:10.24326/as.2007.2.27 reports local sex structure and unequal head production per shoot. Literature ratios cannot substitute for observation-level proportions. PR262 found no usable stage annotations.

One next empirical task only: blind original-image feasibility audit, no classifier trained from angle/outline/colour. Independently annotate stage (bud, anthesis, senescent/fruiting, unknown) and sex morphology (male-like, female-like, ambiguous/other, unknown) using direct floret/anther/pollen/stigma/pappus evidence, not outcome traits. Start with 100 observations per arm in a primary matched panel as a feasibility target, double-label 25%; retain missing/unassessable cases. Preserve original selection, observation and observer weighting; select one head per eligible observation only for an explicitly restricted estimand; do not silently substitute it for multi-head original outcome. If original-image linkage, independent evidence or common support insufficient, stop. If support passes, separate composition and within-class change via sex × stage standardization, report cluster uncertainty and missing-label bounds. No new source access or permission changes, no genetic/causal inference. No main, Part I, manuscript changes or new workflow/model sweep.
