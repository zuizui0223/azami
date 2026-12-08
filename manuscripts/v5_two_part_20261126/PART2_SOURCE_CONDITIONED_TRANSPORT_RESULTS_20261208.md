# Part II — candidate-source-conditioned geometry and transport: verified results (2026-12-08)

## Execution and verification
[Run 47962274079](https://github.com/zuizui0223/azami/actions/runs/47962274079), commit 6954abb6dd9757c033d25e1ff1e6a5a1f87db878, completed successfully. Artifact 16124248885 (98487 bytes). Downloaded SHA256 dc0b19103e97a4a23b805aae9f4cfeb469ac5b6a5e6b1009b7105c69e0e20502 matches GitHub; CRC passed. Local independent aggregate audit: 2 cohort rows, 12 source profiles, 452 geometry rows (348 estimated, including 98 spatially sparse; 104 insufficient), 696 half rows, 226 contrast rows (174 estimated), 452 support profiles, 50 local support rows, 4 distance support rows, 128 distance slots. Recalculated set identities and both directional shares, checked shared source/target thresholds and volume/mass invariance, matched climate/trait contrast arithmetic, group-level count partitions, support proportions, and sum-to-one of chroma classes. Minimum volume ESS 847.999; maximum importance mass error .025910, maximum absolute half-estimate difference .042711. No new P values. Raw inputs not accessed outside the authorized runner; aggregate verification not independent replication.

Cohort exact replay: CA 45875 native/40577 introduced; CV 30560/44077. Raw core95 novelty 10182/13536; geographic core95 novelty 359/7843. Source windows are geographic candidates, not identified ancestry. Full original records retained, equal occupied-cell mass within each group, global raw-native scale, common exact Gaussian KDE h=.5, HDR95, same-dimensional PCA3 climate and trait space. Raw-core95 novelty labels are global native reference labels, not source-specific climate novelty. Shared Monte Carlo proposal, not original R algorithm.

## Geometry: extensive sharing despite a restricted source reference
Pooled raw-core95 novel groups, comparison-volume shares:

| Species | Candidate source | Climate3 | Trait3 | Trait minus climate |
|---|---|---:|---:|---:|
| CA | full native | .56954 | .98950 | .41996 |
| CA | west Europe | .26873 | .95426 | .68553 |
| CA | east Europe | .18622 | .99052 | .80430 |
| CA | west/east equal | .28160 | .98430 | .70270 |
| CA | Europe pooled | .27684 | .98762 | .71078 |
| CV | full native | .373776 | .937396 | .563620 |
| CV | west Europe | .234833 | .945354 | .710522 |
| CV | east Europe | .260341 | .934156 | .673815 |
| CV | west/east equal | .280675 | .949429 | .668754 |
| CV | Europe pooled | .281855 | .949729 | .667874 |

Original geographic bridge values CA .565484/.992044, CV .368780/.937227 are numerically similar under the new proposal (climate3/trait3). No exact replay claimed. The current source study adds no sampling intervals. Restriction of source can reduce or increase overlap; do not claim that the highest share identifies the true source.

CV southern novel (2399 observations, 12 blocks): full native climate/trait .220263/.909354; west .201387/.896214; east .180260/.922034; equal mixture .210031/.912523; Europe pooled .209986/.914734. Southern CV trait share range across evaluated sources: Australia .87835–.90356 (196 obs, 4 blocks), South America .9104–.91995 (1173, 2 blocks, sparse), Africa .91030–.92953 (1025, 3 blocks). Japan 4 and NZ 3 novel observations; no novel geometry estimate. The Japan window is not an ancestry assignment. CA southern novel (339 obs, 2 blocks) trait share .853080–.913681 across direct native reference candidates. CA Australia and NZ North America-mediated hypothetical reference gives trait shares .97646 and .79000, respectively; each target has one spatial block. This is descriptive compatibility, NOT evidence for the historical route. 

All 82 estimated source-by-target contrasts for raw-core95 novel records (37 CA, 45 CV; nested groups and overlapping sources, not 82 independent trials) show trait3 share above climate3 share. Minimum point gaps .040835 CA and .051801 CV; all 164 corresponding balanced-half gap estimates positive, minimum .033218. Of 92 analogous-climate contrasts, 86 positive; total 168/174. Since comparisons are conditioned on global climatic novelty and geometry is sensitive to the reference, this does not constitute an independence/causality test. Main finding: broad native floral repertoire compatibility is not confined to pooling the entire native range. No statistical inference across source scenarios or between species/hemispheres.

## Climate-transport and distance gates: NOT identified
Original fixed climate caliper RMS <=.5196152423 in standardized 5 axes, max axis <=1, at least 20 source observations from at least 3 occupied cells. No extrapolation or post-result relaxation. Source-specific coverage of pooled novel observations:

| Species / boundary | Novel n | All native | West Europe | East Europe | West/east union |
|---|---:|---:|---:|---:|---:|
| CA raw | 10182 | 2746 (26.97%) | 32 (.31%) | 0 | 56 (.55%) |
| CA geographic | 359 | 0 | 0 | 0 | 0 |
| CV raw | 13536 | 631 (4.66%) | 105 (.78%) | 26 (.19%) | 153 (1.13%) |
| CV geographic | 7843 | 349 (4.45%) | 19 (.24%) | 1 (.013%) | 23 (.29%) |

For CA southern raw novelty 339: all native and west 20 each, east zero. For CV southern raw novelty 2399: all native 58, west 55, east zero. CV South America has zero eligible climate analogues even in the full native reference for all 1173 novel observations; Australia 12/196 full native and west, Africa 46/1025 full native and 43 west. These counts depend on the fixed caliper, observed reference coverage and sampling, not proof of absolute climatic nonexistence. The equal west/east and pooled Europe support sets are identical because they contain the same records; only conditional weights differ.

Common support of all four primary sources across ALL introduced records: CA 1029/40577 (2.54%), CV 1030/44077 (2.34%). After minimum destination support, CA 1029 and CV 1024, each in only one destination and seven blocks; southern CA 0/960, CV 2/7249 before destination gate, zero retained after. Consequently ALL 128 predefined distance coefficient slots are unavailable; no beta columns. The previous negative pooled CV raw geographic-distance association is a different unconditioned estimand and must not be presented as source-adjusted. 

All 50 local-support rows insufficient; only CV raw-core95 other North America yields 82 analogous and 1 novel record in one shared stratum, also counted in nested north/pooled summaries. All other rows zero after both-class common-support restriction. No local_transport.csv is produced by design; no residual low/middle/high frequency differences estimated. Bridgehead common-support comparisons are unavailable. Successful job does NOT imply successful inferential fit.

## Decision
Keep source-conditioned geometry as descriptive robustness for the strong primary repertoire result. The proposed climate-adjusted source frequency and geographic-distance tests are unidentifiable on the frozen common-support target. Do not relax calipers to recover an effect, pool across different source-specific supported samples as though they were matched, or infer climate-mediated selection from failed transport. Source-only marginal profiles (e.g., CV reference middle chroma fraction west .641854/east .632090/North America .588393) are not predicted introduction compositions. Real founding ancestry, source mixture weights, historical transport lengths and pre-introduction phenotype distributions remain unavailable.

Stop further model fitting on this target; no new workflow. A distinct future question is a geographically supported source-specific or pairwise transport study with explicitly different target populations, or independently validated extrapolation, not a substitute for the failed common-support contrast. To test whether source history rather than adaptation explains redistribution, prioritize independent genetic source assignment and measured fitness/common garden evidence. Previous geographic-standardized frequency-shape candidate remains exploratory and its separate weighted uncertainty workflow remains unexecuted. No changes to original manuscript/poster/main, no raw-record export.
