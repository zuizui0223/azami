# GLiM geology RF — verified empirical completion and hydrogeology extension (2026-12-13)

Run49093337613 at372b7f81b399b6db8b2faddd4717abc5bd248cc4, all four species/weight jobs SUCCESS. Actual downloaded aggregates16667980251 (CV observer, ad59403e21ccd873645651ccb904401d438becff5cef2f0a6cf25f8512f81b2e),16667836341 (CA observer,469f6a0c694c5075351b709caff5152d4eab6b5e3e6d93ce1dd8517e11e39f64),16667542551 (CA record,92cf4b201d4fbd0c9b7d72d902c9b1daf10b3202f680e7d1425f3fc2ce2acaf0),16666924390 (CV record,687acfe53b73a90532f77cc347073d2b1ea45b2092f317d09afc85bf214e545c). All44 ZIP CRC members and provider SHA256s pass. Independent aggregate audit84998 numeric/boolean checks, max1.3944401189291966e-13; all13 derived output files byte-identical on rerun. Initial audit failed on pandas Series.mean method rather than the 'mean' column; corrected explicit column access and reran all four; no change to empirical model. 1440 cell,1040 score,2160 joint-state,240 contrast,1040 increment rows; exact prior support, normalization, tail reconstruction, variance partition, four-cell J, paired score and gap algebra checked. Actual raw forests and bootstrap quantiles not independently rerun. Maximum empty-leaf fallback .000124644 (CA record), other3 zero. 

Original fourteen-feature complete CA45875/40577, CV30560/44068. Geology-complete CA44265/38070, CV29053/39926. Prior common CA28456/16465, CV21456/16500; exact geology common CA26702/14444, CV20057/14251, total75454 observations. Same target rows in all four RF panels, both weights. Retains91.60% CA and90.39% CV prior common support. Coarse .5-degree GLiM rock category, not actual local root substrate.

## Main result: no consistent incremental geology explanation
Both with and without pH/clay, none of360 matched species/endpoint/cell/metric geology-addition comparisons has a same-sign pointwise interval excluding zero under BOTH record and observer weights (720 weight-specific rows; includes signed J, absolute marginal gap, proper score and joint-gap comparisons). Individual positive/negative pointwise results remain; not an equivalence test, no multiplicity correction or independent species-by-effect test. All own-response absolute marginal gap increments include zero in both weights. Geological categories do not consistently improve the native-only frequency/mean/variance reconstruction. 

| CV endpoint / method | Observed I-N | base14 native switch | base14+geology native switch | base14 J | base14+geology J |
|---|---:|---:|---:|---:|---:|
| High chroma record | .102791 | -.003776 | -.002405 | .048627 | .048121 |
| High chroma observer | .085442 | .001980 | .001079 | .052271 | .051782 |
| Chroma variance record | .178147 | -.167262 | -.149040 | .123713 | .106600 |
| Chroma variance observer | .162618 | -.172074 | -.186509 | .118797 | .147231 |

CV observer own-response chroma variance base14 .120090, +geology .115993; native switch still opposite observed direction. CA observed low-angle decrease -.028447/-.031628 (record/observer), native switch base14 -.002321/-.007467, +geology -.004246/-.008279; incremental absolute gap improvement positive interval only record. No robust explanation of CA orientation or high-outline shift.

## Exact descriptive rock-class variance decomposition
On matched geology support, each arm's variance = weighted within-rock-class variance + between-rock-class mean variance. Class weights are arm-specific observed frequencies; no standardization across classes or causal decomposition. 
| species/weight | chroma total I-N | within-class difference | between-class difference |
|---|---:|---:|---:|
| CV record | .178147 | .167274 | .010873 |
| CV observer | .162618 | .153967 | .008651 |
| CA record | -.036008 | -.036103 | .000095 |
| CA observer | -.035134 | -.034573 | -.000561 |

CV within-class component93.8964%/94.6802% of positive increment. CA contraction primarily within-class; record between component slightly offsets. Shares may exceed100% when terms oppose; no intervals for these descriptive ratios. All traits retained. This supports investigation of finer geological/hydrological variation, not a conclusion that geology has no effect. No within-individual/biological variance identification.

## Verified new source and next action
Public original dictionary run49094229192 SUCCESS, artifact16667313395 SHA256 67762c4da92b3cdf9a31434facca7b35f7d79810df8f1c5bf010210705983270; two CRCs, actual 4375-byte publisher file71773 MD5 848d528b91485faa74f4b03566338cae SHA256 769f35d8695da03467aad5351a6708ee63a8dbd81cece6766bfc3335dd3088d8 confirmed. DOI10.5683/SP2/TTJNIU (Huscroft et al.2018). Dictionary explicitly names logK_Ferr_x100_INT (best representation without permafrost), logK_Ice_x100_INT (with permafrost), Porosity_x100, GUM_K source flag, Prmfrst and MEAN depth to bedrock in cm. Despite two-layer framing in article, no independent deep permeability column verified in this data dictionary. Do not invent one, confuse permafrost variants with depth layers, or use ambiguous transmissivity units. Both source/permafrost flags are QC/interpretation variables, not independent root-zone water measurements. 

Public grid implementation4e193fd8 and workflow3d49ea2c: exact publisher file71909,2595563951 bytes,MD5 cf80bc7a21e3ee3191cec7f3cad621e4. One public-only download; verify full MD5/size and compute SHA256, inspect exact field mapping, extract only needed components after disk check and CRC, assert source WGS84 polygon CRS. Fixed .1-degree cell-center sampling of original polygon attributes, not interpolated resolution, mask overlapping polygons, no missing imputation. Output public grid and source receipt only, not giant archive or private sources. This implementation is newly registered, source/grid gate and actual full-file acquisition not yet verified. If actual source field names differ from documented exact Shapefile truncation, report schema and stop, not guess. Subsequent RF uses fixed original 14 variables and actual shallow permeability/porosity/depth on common support, conditional on source validation. No new hydrogeology empirical result.

Local audit script azami_geology_rf_audit.py SHA256 3dc56220794c64e487700e7b8b9c1631f2ad67cde7581e7282d0c979f85fe775; receipt.json fe948b623f27bc9016ace1e6de354e2e17c266db81d7a407b408a982263a4563; variance_decomposition.csv e9dadef6c40dc3f5341e76723084627b7f7fc997c8ec5f3b3ed09341b04aa4b5; geology_increments_summary.csv 40b3adfc68dad6fc23a161b77f2279755eb32bc7c9fa60c043e689b1cf42e767. No private identifiers, keys, new permissions, main/Part I/manuscript changes.
