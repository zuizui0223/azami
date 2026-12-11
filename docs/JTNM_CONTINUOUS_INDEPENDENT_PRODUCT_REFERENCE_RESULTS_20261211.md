# JTNM continuous joint-trait displacement: independent-product reference (2026-12-11)

Author continuation of full joint phenotype x climate analysis. Scope: S2 only; fixed annual climate/record measures, no observer/month matching, S1, external taxa or regression search. While the fixed 4D/6D empirical run48701603034 is calculating, use actual archived continuous marginal density curves to distinguish a joint trait displacement from the displacement induced by combining individual trait marginals independently. This is a retrospective descriptive reference, not an empirical test of independence or a pure dependence-change estimator.

## Verification
Reopened PR253 actual ZIP16406393991, SHA256 b4a2167948ad3d20b586f33cbc08219b24471f671d32e0c5cffa0825a7dc3a6e, all three CRCs pass. COMPLETE,161089 observations,40 summary and1189 scalar curve rows. Original h=.5/step=.25, all keys unique. Exact archived scalar native/target displayed masses and common-mass identities replay (max error7.772e-16); all display ESS>=20. All ten original species/background/adjustment measures retained, including four duplicate raw-background rows; six unique primary measures. Local audit_independent_product_reference.py SHA256 89b2e37db3d6ed45d78eed28dfa5343ef22adbf15435378a20190f75f3c42586. 1001 synthetic cases, no bound violation; second execution three outputs byte-identical. All rows CSV SHA256 a5ba96abee83ef745526ae8bd71f447e21df5dde734ab71b6f869510c8c98001; primary CSV SHA256 0b1f82d8cfece5e33b7d5522af49b023153404bdf6a69f3ff168f69988d0c684; receipt SHA256 2f3d88676c65280ecb68200c539be3201f46f7f242849c4b6b0321024d3fbc9d. Local executable and outputs supplied with the analysis. No new source restoration, image access, or biological replication.

## Exact partial-support reference
Let F_r(T1,T2,T3) be the original joint continuous trait KDE mass and f_{r,j} its scalar marginals. Construct reference U_r=product_j f_{r,j}. D=TV(F_N,F_I) is known exactly from the archive; P=TV(U_N,U_I) is not exactly known because scalar curve display omits some tails. On B=Cartesian product of the shared displayed coordinates, let A=U_N|B and B'=U_I|B, c=.5 sum|A-B'|, u=1-sum A, v=1-sum B'. No renormalization of the displayed densities. Necessarily c+.5|u-v| <= P <= c+.5(u+v). Intersect with the standard product inequality max_j TV(f_Nj,f_Ij) <= P <= 1-product_j(1-TV(f_Nj,f_Ij)). These are conservative deterministic bounds for the fixed smoothed distribution, not sampling intervals. No exact full product-TV or unique dependence effect is inferred.

Signed departure from own independent reference R_r=F_r-U_r. Reverse triangle gives .5||R_I-R_N||_1 >= |D-P|. Thus the distance of D from the P interval is a lower bound on the change in the signed departure fields in the original trait coordinates. It is NOT a change in copula, pure higher-order interaction, causal coupling or evidence that independence holds within either range. Unchanged dependence with changed scalar marginals can alter this reference difference. D-max_j TV(f_Nj,f_Ij) likewise need not be a pure dependence effect. 

|Species/background|D joint|P lower|P upper|D-P interval|
|---|---:|---:|---:|---:|
|CA raw|.045228008|.045220000|.045936285|[-.000708277,+.000008007]|
|CA 200km|.054537946|.055230428|.056380182|[-.001842236,-.000692483]|
|CA full|.052947531|.053582219|.054637031|[-.001689500,-.000634688]|
|CV raw|.062392765|.061181245|.061743774|[+.000648991,+.001211519]|
|CV 200km|.069797710|.067833557|.068595594|[+.001202116,+.001964153]|
|CV full|.068747043|.066763640|.067428927|[+.001318116,+.001983402]|

Missing product mass <=.001756 native,<=.001150 introduced across unique measures. In CV the joint marginal displacement exceeds the independently combined displacement reference in all three measures, by small amounts (approximately .065–.198 percentage points). In CA the two adjusted joint displacements are smaller than product references, raw unresolved. This establishes a nonzero difference in the signed independent-reference departure fields for the fixed densities in five of six measures, not biological significance, a larger evolutionary change, or a universal species difference. These are unconditioned trait marginal comparisons on each fixed probability measure, not climate-conditioned joint comparisons. Do not compare their TV values to normalized common-climate conditional TV as if the denominators were identical.

## Status of full empirical JTNM
Run48701603034, job149702302147: all exact-slice/adjoint/point-evaluation numerical tests, original authorized source restoration, and three immutable benchmark retrievals succeeded. Joint empirical calculation still in progress at this check, no output artifact. No new run, change in code/resolution, or access workaround. Existing 6D integration errors must remain numerical rather than biological uncertainty. To attribute an actual conditional joint discrepancy to trait dependence rather than independent scalar shifts, a conditional product reference is needed at the same common climate measure; scalar conditional TV sums alone provide only bounds. Do not interpret the as-yet-unobserved joint result as a pure trait interaction. Main/Part I/manuscript and original estimator unchanged.

Reproduce locally: python audit_independent_product_reference.py --source azami-continuous-geographic-aggregate.zip --out OUTPUT_DIR.
