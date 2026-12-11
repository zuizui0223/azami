# Azami-only ITV–niche integration: directional dynamics and bounds on conditional displacement

2026-12-10. Scope: two focal thistles only. No external plant trait meta-analysis. NicheGrid focal coverage workflow [48509993720](https://github.com/zuizui0223/azami/actions/runs/48509993720) succeeded, authenticated native summary 46,304 rows, neither Cirsium arvense nor Cirsium vulgare exact-name match; no use of NicheGrid species-specific estimates and no claim that synonyms were exhaustively searched.

## A. Direct arithmetic reanalysis of fixed historical V5 sensitivity

Immutable source [availability_partition.csv](https://github.com/zuizui0223/azami/blob/d523fcced3380f5dcecb3754ceef0f2ff2266a18/analysis/v5/results/invasion_design/availability_partition.csv), blob 53bec02cff51f55d89087d609710afec7204b6ce. All 36 input rows read through GitHub connector in this turn, each four-way mass sum equals 1 (tolerance 1e-10), and conditional common-background expansion/unfilling ratio replayed (same tolerance). No ecological refit. For each species and fixed pair of background and occupancy contours, define E as introduced share outside native main occupied climate conditional on major common background; U as the reciprocal native share outside introduced main occupancy, conditional on major common background. Delta=E-U is a descriptive signed contrast between separately normalized distributions, not a net gain of range area or fitness. Also preserve unconditioned all-arm mass contrast and introduced outside-native-background mass. Background 1.0 denotes historical fixed density floor (0.01% of maximum), not literally all climates. Nine sensitivity settings are not independent trials.

|Species|Background|Occupied core|E %|U %|E-U pp|All-arm mass difference pp|Introduced own-background outside native background %|
|---|---:|---:|---:|---:|---:|---:|---:|
|CA|0.95|0.9|15.168|40.214|-25.046|-8.676|7.552|
|CA|0.95|0.95|8.695|31.798|-23.103|-8.147|7.552|
|CA|0.95|0.99|2.971|22.677|-19.706|-7.070|7.552|
|CA|0.99|0.9|17.020|43.877|-26.856|-16.307|20.982|
|CA|0.99|0.95|12.622|37.391|-24.770|-15.182|20.982|
|CA|0.99|0.99|7.503|28.665|-21.161|-13.122|20.982|
|CA|1|0.9|23.181|46.673|-23.493|-18.138|0.385|
|CA|1|0.95|18.532|40.803|-22.271|-17.583|0.385|
|CA|1|0.99|13.897|32.779|-18.882|-15.112|0.385|
|CV|0.95|0.9|44.116|35.259|8.857|-0.234|28.048|
|CV|0.95|0.95|22.694|19.467|3.227|-0.441|28.048|
|CV|0.95|0.99|5.265|6.505|-1.240|-0.582|28.048|
|CV|0.99|0.9|33.541|22.168|11.373|0.784|40.555|
|CV|0.99|0.95|20.354|12.582|7.772|0.899|40.555|
|CV|0.99|0.99|9.005|3.968|5.037|1.176|40.555|
|CV|1|0.9|36.689|13.390|23.299|14.054|25.201|
|CV|1|0.95|25.105|7.947|17.158|10.831|25.201|
|CV|1|0.99|15.829|3.254|12.575|8.586|25.201|

CA E-U negative 9/9, range -26.856 to -18.882 pp; CV positive 8/9, range -1.240 to +23.299 pp. CV E-U exceeds CA E-U in 9/9 fixed paired specifications. Unconditional mass contrast CA negative 9/9 and CV positive 6/9, CV greater than CA 9/9. Primary .99/.95 CA -24.770 pp conditional/-15.182 pp unconditional, CV +7.772/+0.899 pp. Distinguish robustness of ordering from absolute classification. Introduced exterior mass varies strongly with background contour, CA 0.385–20.982%, CV 25.201–40.555%; CV greater than CA at all three specifications. These are historical annual PCA2, density-background-dependent observed occupancy metrics; not original core95 novelty labels, not continuous excess mass in PR241, not independent species-level inference or causal introduction effects.

## B. A trait-conditioned lower bound after exactly common smoothed phenotype composition and climate availability

Immutable source [verified D1 summary](https://github.com/zuizui0223/azami/blob/3471c4400cd16b7d6b1733c248bab99e0314c3d2/analysis/v5/PART2_AVAILABILITY_STANDARDIZED_NICHE_RESULTS_20261210.md), blob 44388fe5487dc3eaae5f36b74f3fac143c49e4d3. The previously verified study generated normalized product-kernel joint distributions in annual PC3 environmental space and three-dimensional image-phenotype space, first applying common background and then matching the phenotype marginal exactly. Here we derive a new descriptive mathematical bound from the eight published rounded whole-range rows; original archive bytes not independently reopened in this turn.

Let m(t) be the normalized common smoothed phenotype marginal, K_N(e|t), K_I(e|t) the conditional climate distributions of these two standardized joints, and d(t)=TV(K_N(.|t),K_I(.|t)) in [0,1]. Marginal climate TV D=TV(integral m K_N, integral m K_I). By triangle inequality D <= integral m(t)d(t)dt (also exactly holds on the finite lattice). For any fixed 0<=h<1, integral m d <= h+(1-h) Pr_m[d>h]; hence Pr_m[d>h] >= max(0,(D-h)/(1-h)). This is a sharp distribution-free lower bound from D alone, not the estimated fraction of real biological morphs, populations, individuals, or climate tolerances. A zero bound is uninformative, not evidence of no shift. Conditioning is after the two standardizations, not a historical causal intervention; current sampling, available environment, unmeasured traits and source history remain.

Separately, before phenotype matching but after common-background standardization, a hypothetical identical conditional climate kernel K in both ranges would imply TV(P_N K,P_I K) <= TV(P_N,P_I)=1-alpha, where alpha is the common adjusted phenotype mass. This is the contraction property, not causal fraction explained. Observed background-standardized climate TV greatly exceeds 1-alpha in all eight rows. Therefore differences in measured phenotype composition alone with a common kernel cannot reconstruct these *standardized observed distributions*. Not a rejection of shared physiological response, since observed kernels need not equal biological response functions.

|Specification|Climate TV after background only|Composition-only TV upper bound (1-alpha)|Climate TV after both standardizations|Lower bound on matched phenotype mass with conditional climate TV > .25 (%)|Lower bound at > .50 (%)|
|---|---:|---:|---:|---:|---:|
|CA 200km record|0.523422|0.054538|0.522793|36.372|4.558|
|CA 200km observer|0.518433|0.056062|0.518201|35.760|3.640|
|CA full WCVP record|0.527997|0.052948|0.527472|36.996|5.494|
|CA full WCVP observer|0.525600|0.055839|0.525477|36.730|5.095|
|CV 200km record|0.323615|0.069798|0.324616|9.949|0.000|
|CV 200km observer|0.329412|0.061089|0.330617|10.749|0.000|
|CV full WCVP record|0.346748|0.068747|0.347984|13.064|0.000|
|CV full WCVP observer|0.349244|0.059190|0.350684|13.424|0.000|

Thresholds .25 and .50 are illustrative reporting points on the analytic bound, not optimized cutoffs or significance thresholds. A conservative half-last-digit subtraction (0.0000005) from the published six-decimal D used for tail bounds. At h=.25 CA >=35.760–36.996% across specifications, CV >=9.949–13.424% (each bound corresponds to its own standardized common phenotype marginal). At h=.50 CA >=3.640–5.494%; CV bound zero, uninformative. These are deterministic bounds for estimates, not statistical confidence bounds; smoothed phenotype neighborhoods and species-specific PC scales, not biological species differences in adaptability. The four whole-range specifications per species and nine V5 specifications are sensitivity settings, not replication. Do not combine V5 PCA2 contour differences and D1 PC3 TV as if same estimand.

## C. Main biological interpretation and limits

Current Part I and II suggest that the diversity of observed floral phenotypes and the climatic occupancy of those phenotypes are distinct. Different native-to-introduced occupancy patterns coexist with large repertoire sharing; even when equalizing the measured phenotype mixture and a common climate-availability reference, substantial climate occupancy differences persist. This directly applies the ITV question to the focal thistles: mixture-frequency redistribution alone is not enough to reconstruct their occupancy displacement. PR241 additionally localizes CV low-chroma reduction in the photographed-month excess mass under full weights, but depth16 reversals and weak support prevent a universal conclusion; CA lacks the same localized response. Do not conflate excess probability mass with historically new climate or infer genetic selection. Existing native calibration and PR242 founder-source alternatives remain. No new ecological model, causal claim, P values, revised R1–R4, manuscript or main edits.

Reproduction: read the pinned CSV, group by species/background/occ_core, validate sum(shared_core, shared_outside_other_core, outside_other_background, outside_own_background)==1 and conditional ratio shared_outside_other_core/(shared_core+shared_outside_other_core), then subtract the native ratio from the introduced ratio. For B read the named D1 table columns (not positional offsets), subtract alpha from 1 and apply max(0,(D-0.0000005-h)/(1-h)). All arithmetic executed through code in this turn. Preserve source precision and all rows.
