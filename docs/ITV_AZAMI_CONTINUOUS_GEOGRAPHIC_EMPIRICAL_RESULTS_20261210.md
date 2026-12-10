# Continuous phenotype frequency and geographic climatic breadth — empirical completion (2026-12-10 JST)

Author's primary scope: continuous traits, annual climate, equal record weights, frequency and probability; no hard phenotype categories. PR253 extension design 011cc752, exact validated module 304034db, empirical entrypoint c2919e83, workflow a6a2d41c. Run [48550475601](https://github.com/zuizui0223/azami/actions/runs/48550475601) job149165812859 SUCCESS, original source restoration, old hard-state replay, new continuous analysis, private cleanup and both aggregate uploads successful. Source authorization/restoration unchanged from prior PR253; earlier separate v0.3 access failure not retried. Actual continuous aggregate ZIP16406393991 independently downloaded/opened in current analysis environment, SHA256 b4a2167948ad3d20b586f33cbc08219b24471f671d32e0c5cffa0825a7dc3a6e verified, all3 CRCs pass, COMPLETE receipt. 161089 records (CA45875/40577 and CV30560/44077 native/introduced), 40 complete summary rows, 1189 scalar curve rows, zero memory-gate failures. Unique keys, all display ESS>=20. Independent arithmetic max errors: within/between and geography integration <=4.44e-15; pointwise curve component sum <=2.66e-15; common weighted component delta <=4.13e-14; probability cross-tab <=4.44e-16; gain/loss weighted delta <=3.06e-14; scalar displayed common mass integration <=6.66e-16. All 30 scalar settings cover >=99.9188% of their common trait probability mass. This is verification of actual outputs, not a new independent raw fit.

## Continuous estimand
T is the original Gaussian-smoothed continuous native-standardized phenotype coordinate (h=.5 native SD, .25 numerical quadrature, no morph boundaries), E annual native PC3. Common trait density m(t)=min(p_N,p_I)/integral min; p_r uses original record weights or optional original D1 common-availability reweighted record mass. B_r(t)=trace Cov(E|T=t) (raw climate coordinates or original latent climate lattice after reweighting; distinguish estimands). A loss/gain portion is defined by the signed local density change, not a discrete morph group or relative abundance of individuals. The reported probabilities integrate over m; no interpretation as chance of establishment or fitness. All numerical common mass retained; local ESS>=20 is only a scalar curve display guard, not an inference gate.

## Joint continuous 3-trait results
|Species|Climate measure|Common trait mass|Broadening mass (%)|Density-loss mass (%)|Loss AND broadening mass (%)|Broadening conditional on density loss (%)|Broadening conditional on density gain (%)|Mean breadth change loss/gain|Mean common breadth change|
|---|---|---:|---:|---:|---:|---:|---:|---|---:|
|CA|Raw coordinates|.954772|97.5101|42.9995|41.7414|97.0741|97.8391|.368741/.345178|.355310|
|CA|200km availability|.945462|97.2095|43.8211|42.4085|96.7764|97.5473|.463159/.479411|.472289|
|CA|full WCVP availability|.947052|71.0250|42.7626|25.4419|59.4955|79.6388|.077132/.118947|.101065|
|CV|Raw coordinates|.937607|99.9651|57.1023|57.0901|99.9786|99.9470|3.702121/3.226965|3.498290|
|CV|200km availability|.930202|99.8393|64.4972|64.4657|99.9511|99.6363|1.786000/1.253550|1.596965|
|CV|full WCVP availability|.931253|99.8955|63.9392|63.9126|99.9584|99.7839|2.337150/1.782008|2.136961|

CV loss portions have greater mean breadth increments than gain portions in all three distinct specifications (ratios 1.1472, 1.4248, 1.3115). This is true in the fitted observed distributions, not evidence of a tradeoff or independent tests. CA not uniform. The raw smoothed-climate rows repeat across background labels and are not independent evidence; all 40 rows preserved in original output.

## Geography of the continuous breadth changes
Common joint phenotype-weighted signed decomposition.
|Species|Climate measure|Computational kernel|Within TDWG3 recorded climate means|Between TDWG3 within TDWG1|Between TDWG1|Total|
|---|---|---:|---:|---:|---:|---:|
|CA|Raw coordinates|0|.149936|.639961|-.434587|.355310|
|CA|200km availability|.062512|.028551|.842822|-.461596|.472289|
|CA|full WCVP availability|.055097|-.012016|.612715|-.554731|.101065|
|CV|Raw coordinates|0|.344519|2.503112|.650658|3.498290|
|CV|200km availability|.042872|-.472889|1.794451|.232531|1.596965|
|CV|full WCVP availability|.039973|-.448282|2.396902|.148368|2.136961|

In CV primary 200km, both density-decreasing and density-increasing portions have negative within-TDWG3 recorded-mean contrasts (-.37991 / -.64180) and positive intermediate regional contrasts (1.86168 /1.67232). Full WCVP same sign; raw within-region contrasts positive (+.48405/+ .15879). Thus between-region differentiation robust to original availability adjustment; local narrowing conditional on the adjustment. Geography is botanical TDWG3, not actual local population/individual, and not literal continents for TDWG1. Different geographic units and available climates remain.

## Scalar chroma example (CV 200km common availability)
At native-standardized chroma t=-1: native/intro density .278161/.243256; breadth4.236229/6.153702. At t=+1: density .209464/.239354; breadth4.379804/5.580866. The full scalar curve has 36 supported quadrature points and 99.9968% common mass display coverage. All three scalar projections show positive mean breadth increments in both density-loss and gain portions, nearly all common mass broadens. This extends the hard-state result without hard morph cutpoints; original photo measurement, spatial sampling, unmeasured traits, ancestry, and partial background support remain unresolved. Probability mass is not number of distinct trait values or probability of adaptation; no sampling confidence interval or formal significance test.

Conclusion: measured continuous phenotype repertoire is broadly shared and has reweighted frequency density, while the occupied climate distributions conditional on similar phenotypes broaden broadly in CV. The increase is geographically structured. Frequency gains do not identify the phenotypes driving climate breadth. Do not infer genetic change, local physiological tolerance, adaptive tradeoff, or generality across taxa. No Part I/main/manuscript changes. Original aggregate and all earlier adverse results preserved.
