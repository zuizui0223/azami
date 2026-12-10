# JTNM v0.2 source-free interpretation check
2026-12-10. Independent local finite-probability arithmetic, not a new empirical result and not the exact workflow module.
All three examples have the same two equally frequent phenotype states and same four equally frequent climate states E=(-2,-1,1,2), climate covariance trace 2.5. Shared joint has all eight probabilities .125; directional joint rows (.25,.25,0,0)/(0,0,.25,.25); nonlinear split rows (.25,0,0,.25)/(0,.25,.25,0).
|Scenario|Total climate breadth|Within-phenotype fraction|Between-centroid fraction|Mean conditional-to-species niche TV|
|---|---:|---:|---:|---:|
|Shared niche|2.5|1|0|0|
|Directional partition|2.5|.1|.9|.5|
|Nonlinear partition with identical centroids|2.5|1|0|.5|
Local NumPy assertions passed on exact variance identities and expected values. The third case shows why within-phenotype breadth fraction alone is not evidence of niche sharing: conditional climate distributions can be separated without any centroid differentiation. Direct conditional TV is complementary. With directional rows reversed in a second range at identical climate and trait marginals, marginal climate TV=0, mean conditional climate TV=1, signed-shift heterogeneity TV=1. With identical trait distribution and relative climate use, but background probabilities (.8,.2) versus (.2,.8), raw TV=.6 and common-availability adjusted TV=0. These are constructed counterexamples, not real thistle effects.
JTNM v0.2 code commit 6d03bc53591716fc355717bb0e95ba259eda27be; workflow f1ff641b38079098586456f687467ec53a0b4c17, [run 48527082475](https://github.com/zuizui0223/azami/actions/runs/48527082475). Job 149084535947 reports successful workflow module self-tests (including actual small D1 lattice joint conservation), separate from the independent examples above. Original S2 restoration is in progress at this checkpoint; no empirical v0.2 result claimed. Existing R1–R4, D1 and JTNM v0.1 remain unchanged.
