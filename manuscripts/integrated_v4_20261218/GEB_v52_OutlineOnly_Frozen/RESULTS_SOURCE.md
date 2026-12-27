# GrabCut full remeasurement and matched ecological replay — 2026-12-27 JST

Original detector archive restored and verified; [full run 51749200579](https://github.com/zuizui0223/azami/actions/runs/51749200579), encrypted observation artifact 17933292353. 1,255,791 heads / 637,745 photographs / 406,582 observations; measured 968,679, mask failures 283,381, download failures 3,727, other failure 4. 369,207 observations have a new projected outline median (90.81%); head yield 77.14%. Canary 112/128 measured (97 rectangle, 15 seeded rescue). Not a calibrated anatomical trait. Original angle/chroma unchanged.

[Paired replay 52034462368](https://github.com/zuizui0223/azami/actions/runs/52034462368) all three jobs succeeded. 149,705 of 157,822 original S1 eligible observations match (94.86%; 241/242 taxa).

## R1 global three-trait density overlap
Original full beta 0.0371838 [0.0197463,0.0546213], climate affinity 0 to 0.9 contrast +4.6582 pp [2.4737,6.8428]. Original matched beta 0.0366570 [0.0195864,0.0537277], +4.5516 pp [2.4320,6.6711]. GrabCut matched beta 0.0420892 [0.0250599,0.0591186], +5.1872 pp [3.0885,7.2859]. 28,920 pairs, 152/152 delete-block fits. No formal test of difference between coefficients. Cross-continent refit still pending. [R1 result log](https://github.com/zuizui0223/azami/actions/runs/52034934415).

## R2 one-degree regional model
All nine covariance fits converged. Matched 62 taxa / 7,035 cells / 145,911 eligible observations. Rain–angle +0.113888 [-0.004723,0.232498], radiation–angle -0.185628 [-0.352304,-0.018952], precipitation seasonality–chroma +0.205144 [0.083605,0.326682]. Identical between old/new matched because those traits unchanged. All five new outline intervals include zero. [R2 result log](https://github.com/zuizui0223/azami/actions/runs/52034751815).

## R3 whole-range
C. arvense original full 0.954772, original matched 0.954403, new matched 0.956598 (42,949 native /38,134 introduced); C. vulgare 0.937607, 0.936369, 0.936407 (28,407 /41,375). Shape change does not materially alter floral overlap. [R3 result log](https://github.com/zuizui0223/azami/actions/runs/52034857736). Original PCA-env exterior labels fixed in [additional run 52034639182](https://github.com/zuizui0223/azami/actions/runs/52034639182), completed successfully. In the fixed native climate core exterior, C. arvense overlap 0.952275 (old matched 0.950313), exterior floral 95% HDR volume inside native floral HDR 0.990778, reciprocal native volume covered 0.914258 (9,404 exterior records). C. vulgare overlap 0.953252 (old matched 0.953814), exterior volume inside native HDR 0.996473, reciprocal native volume covered 0.919808 (12,678 exterior records). These are directional volumes, not probability mass. Full-dimensional climate overlap, native-region and matched-depth comparisons still to be recomputed on matched observations. Do not infer absence of local plasticity from whole-range overlap.

No manuscript or frozen outputs replaced. Rectangle-only versus rescue sensitivity is pending.
