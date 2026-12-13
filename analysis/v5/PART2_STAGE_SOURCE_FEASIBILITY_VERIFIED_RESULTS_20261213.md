# Stage/sex annotation feasibility — verified original-source audit (2026-12-13)

PR299 [run 49045474522](https://github.com/zuizui0223/azami/actions/runs/49045474522) SUCCESS at ce65548d. Downloaded exact aggregate artifact 16646858279, SHA256 78f6cee5e7569763a192562861077f24aca86db6ce529772be53f2e77cdf6b1a; all five ZIP member CRCs pass. Local audit: 98 checks of declared row counts, original cohort totals, strata and metadata/annotation/image category sums, eligibility inequalities. 800 fixed observer-stratum observations and160 fixed photos, no replacement or outcome-driven selection. The 800 strata-specific observer draws need not be 800 globally unique observers.

| Species | Range | Original all-wild records | Observations sampled | Metadata available | Same taxon and roster | Phenology annotation | Photos sampled | Both-license eligible and decoded |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| CA | native |78646|200|199|198|5|40|0|
| CA | introduced |70964|200|199|198|15|40|3|
| CV | native |62368|200|200|199|11|40|3|
| CV | introduced |85644|200|199|198|17|40|1|
Total 797/800 metadata,793/800 same current taxon and original photo roster,48/800 eligible observation-level reproductive annotation,7/160 decoded (all >=256px minimum side); 150 license/credit gate failures,3 taxon changes, no blocked/network/decode failures. All seven archive-eligible selected photos were decoded; current-license-eligible count9, not equivalent to archive eligibility. S2 only: 399/400 metadata,398 same taxon/roster,29 phenology annotations,4/80 photos decoded.

Eligible annotation categories among all 800: open only14, bud only5, fruit only4, multiple reproductive13, no flowers/fruits12; 335 unannotated,410 schema missing,4 not eligible,3 unavailable. S2 only: open10,bud2,fruit3,multiple12,no flowers/fruits2; 144 unannotated,225 schema missing,1 not eligible,1 unavailable. Do not equate omitted annotation schema with true annotation absence. 20 metadata and7 image requests, no rate block. No validation of sex, actual capitulum developmental stage, label accuracy, original measured photo pixel identity, or classifier.

Official iNaturalist definitions: https://help.inaturalist.org/en/support/solutions/articles/151000191830-what-are-the-definitions-of-inaturalist-annotations- and https://help.inaturalist.org/en/support/solutions/articles/151000170738-how-to-use-inaturalist-search-urls . Term12 (flowers/fruits) records at least one structure in the observation, multiple stages allowed, not a verified label of the specific head measured in a photo. Sex term9 female10/male11/undetermined20 was not queried by original PR299. The image license/credit requirement is a conservative project design gate, not a statement that all other images are inaccessible or illegal to inspect. No relaxed license rule or current photo inference.

## Next bounded gate
Audit the complete original archived photo roster for both focal taxa, using exact original S2 and non-S2 counts and the identical archive CC0/CC BY/CC BY-SA plus attribution requirement. Quantify whether any eligible photo exists per observation and whether that eligibility changes measured phenotype margins, including same geographic-month contexts. No new image retrieval, no external requests using private observation IDs, no new stage/sex labels, no proxy treated as biological ground truth. Original full cohort and all previous scientific locks retained.
