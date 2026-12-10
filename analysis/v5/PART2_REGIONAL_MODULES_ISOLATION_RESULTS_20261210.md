# Integrated regional head-space modules, variance and isolation — 2026-12-10 JST

## Verified empirical completion
Run 48449297978 SUCCESS, job 148821045287; artifact 16357217794 actual mounted ZIP SHA256 05d389c302824dcdbf4866fd61184f743edbce20f0b7ccbd01b3394c67d09a6d matches API, all seven members CRC pass, receipt COMPLETE. Source cohort 161089. Existing whole-head atlas run 48447547976 artifact 16354909785 SHA256 009e226a9260a428c5bc839fcc6faf87b166f65c3c39a2026a277fbbf75fde87 independently reopened and checked. Local aggregate-only execution of repository join logic: all 501 support rows exactly equal, all seven count fields match across 421 regional summaries, 2526 marginal rows, 1684 variance rows. Combined 2947 subset rows, 1263 Shapley rows, 280 correspondence rows, 96 local-dispersion rows. Joint TV allocations sum exactly within 3.33e-16; zero subset monotonicity violations. Within/between-cell variance identity max error 1.52e-14. Marginal numerical minimum ESS3344.08/4096, median half TV difference .001776, max .026209; not sampling uncertainty. Aggregate output ZIP created locally, SHA256 afcc240fa78b2c95b425f8229fb8cd5701ee2feb3669c4b1c1080854bd02fb16, 8 members CRC pass. No independent refit of private sources outside authorized runner.

## Whole and projected head-space overlap
Same three photographic traits as Part I; whole contemporary native reference, raw observation kernels, h=.5. Primary equal 1-degree cell/observer weights. Same support/draws across all 7 subsets. Not geometric HDR sharing or same estimand as previous R3.
| species/scope | angle | chroma | outline | angle+chroma | angle+outline | chroma+outline | joint |
|---|---:|---:|---:|---:|---:|---:|---:|
| CA all |.94623|.95201|.97104|.92776|.93965|.93761|.91316|
| CA north |.94963|.94866|.97024|.92879|.94082|.93391|.91208|
| CA south |.89979|.97636|.95463|.88443|.88079|.93449|.85134|
| CV all |.99415|.95327|.97890|.94941|.97262|.94349|.93448|
| CV north |.99376|.93359|.97840|.93193|.97190|.92553|.91797|
| CV south |.98223|.96222|.97268|.95944|.95634|.94533|.92688|

TV allocations angle/chroma/outline: CA all .03535/.03348/.01801; north .03228/.03622/.01942; south .08875/.02362/.03630. CV all .00664/.04165/.01723; north .00596/.05923/.01684; south .01526/.03077/.02709. Record weight CA all .018883/.013956/.011563, south .030326/.017136/.025842; CV all .004597/.055623/.002592, south .013959/.031856/.007531. CA southern angle marginal overlap record .96809 vs north .96874; pronounced primary angle contrast is weight-sensitive. CV southern chroma overlap .96011 vs north .92752 under record weighting, same direction as primary. Joint TV allocation mathematical, not causal or statistical component-difference test. High overlap not equivalence. Monotonicity of TV under marginalization is expected, not evidence of specific coordination changes. No all-nine/27-trait claim.

## Exact 1-degree cell within/between covariance trace
Ratio to corresponding whole-native component, not to native total for both components.
| species/scope | total ratio primary | within-cell ratio primary | between-cell ratio primary | within-cell ratio record | between-cell ratio record |
|---|---:|---:|---:|---:|---:|
| CA all |.838330|.978499|.603318|.902517|.576190|
| CA north |.831162|.978378|.584336|.903611|.551613|
| CA south |.925269|.980167|.833224|.857402|1.571714|
| CV all |1.017459|1.028299|.994901|1.027623|.774323|
| CV north |1.040467|1.067646|.983908|1.047160|.737480|
| CV south |.925656|.894517|.990456|.928365|.756921|

CA all primary total decrease largely between-cell means, not a uniform decline within cells: native total2.879943=within1.803986+between1.075957; introduced2.414344=1.765199+.649145. Both weights retain relative between-cell contraction; record weighting also shows within-cell contraction. CA south between-cell direction reverses under record weights and only four spatial blocks. CV south within-cell lower under both weights; CV overall within-cell at/slightly above native. Module ratios in primary CA all within chroma1.01172/angle .97255/outline .95408; CV south .83724/.95126/.89084. This refines earlier broad TDWG3 within-region dominance and regional total variance, not local population/individual genetic variance. No intervals for these ratios or direct group-difference tests.

## Observed occupied-cell isolation
All 297622 wild observations used to define same-species/same-range occupied 1-degree cell roster before trait screening. Primary fifth other occupied cell distance, nearest sensitivity. Whole recipient region comparisons TDWG3 equal region:
| module | CA rho isolation5 vs TV, cell/observer | CV rho | CA record | CV record |
|---|---:|---:|---:|---:|
| joint |+.49584|+.23636|+.49593|+.25960|
| angle |+.45086|+.22915|+.36353|+.40848|
| chroma |+.32778|-.01159|+.29005|-.01846|
| outline |+.41864|+.29761|+.40072|+.38037|
CA51 regions/3 continents, CV76/6; descriptive shared-reference statistics, not independent regions. CV leave-one-continent primary joint range +.20836 to +.57719. CA no valid leave-continent gate. Primary isolation vs records -.34582/-.28284, record weighted -.55995/-.37744. On same supported split-observer regions CA50/CV74, TV rho +.46535/+.18327; signed crossfold embedding discrepancy rho +.44211/-.20231 (record +.22929/-.02344). Different metric, not exact TV bias correction. CA direction persists, CV does not. Do not label isolation a causal determinant or validate global founder mechanism. Mean regional within-cell ratio vs isolation rho -.39864/-.34947 primary, -.40914/-.42217 record; shares sampling support confounding.

## Local dispersion across distinct observers at same 1-degree grain
All eligible >=10 observer cells equally weighted, expected half squared difference across two distinct observers, not raw within-cell covariance or plant-level genetic diversity. 
| species/range/scope | cells/blocks | mean dispersion | rho isolation5 | rho isolation1 |
|---|---:|---:|---:|---:|
| CA native |473/16|2.853237|-.227680|-.234446|
| CA intro all |386/12|2.494166|+.033311|+.054491|
| CA intro north |370/10|2.503957|+.045541|+.064303|
| CA intro south |16/2|2.267751|-.117647|-.115045|
| CV native |377/10|2.947053|-.076160|-.088996|
| CV intro all |485/24|2.930383|-.190141|-.162480|
| CV intro north |388/15|2.977869|-.093509|-.060339|
| CV intro south |97/10|2.740436|-.074436|-.056443|
CA all intro joint dispersion has no negative association with same-range isolation; CV weak negative pooled, weaker each hemisphere. CV intro module isolation5 rho chroma -.22625/angle -.12528/outline -.08027; CA -.03635/+.01386/+.15221. CA native already negative; not specific to introduction. Intro dispersion also correlates with observer count CA+.28057/CV+.26294, and CA south +.83683 with only16 cells. The well-observed cell gate excludes much isolated support; CA southern mean isolation5 on eligible cells139.38km vs full primary southern observation-weighted534.88km. Do not infer absence of effect in excluded populations. Pooled correlations and local mean differences descriptive only.

## Interpretation
(1) Extensive contemporary native phenotypic repertoire resemblance persists across introduction and modules. (2) CA lower overall variance is disproportionately a narrowing of geographic means at the 1-degree support; not simply strong local diversity loss. (3) Observed isolation and regional distribution difference correspond descriptively for CA, with same-direction alternate observer metric, but CV is metric-sensitive; local dispersion does not consistently decline with isolation across species/hemisphere. Thus no uniform founder signature. Actual founder origins, numbers, repeated introductions, genetic flow and selection unmeasured. No new prediction, rarity regression or boundary model. Preserve all older nulls. No main/manuscript changes. This completes author-requested module/isolation descriptive analyses; independent invasion history/genetic evidence would be needed before attributing patterns to founders.
