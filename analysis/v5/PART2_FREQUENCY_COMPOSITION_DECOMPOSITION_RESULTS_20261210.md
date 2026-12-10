# PR224 — verified two-sided climate-composition comparison: support-limited (2026-12-10 JST)

The PR224 description still said pending. Recovered the original branch push run through the GitHub Actions branch listing: [48459074083](https://github.com/zuizui0223/azami/actions/runs/48459074083), head 01b440046c3c61c3e2ded2007a6eacf0cfd080f9, SUCCESS. No rerun. Original fixed design at PR224 remains controlling.

## Aggregate audit performed in the local container

Downloaded the actual original ZIPs and compared SHA256 with the Actions API:
- CA 16359419083, 1558423b81293c5c85dc8c025877973d022e1ec56d014a7bbd99d436b7670dbb.
- CV 16360292513, b50ce585e5d0de74e01bc1166b1d844b4d00cec2907b94a71d5e380e75325307.

All 14 ZIP members pass CRC. Both receipts COMPLETE. Read 8190 decomposition rows, 968 scores, 81 coverage, 12 split, 4 support, 78 full observed rows. Independently checked unique keys, source totals, common-support nesting, block/half coverage masses, all decomposition identities (maximum component error 2.22e-16), symmetric-reference and constant-reference identities, joint-to-marginal probability reconstruction, Brier contrast identities and full observed differences. Both species' effect and score tables are descriptive_only, valid_bootstrap=0, all intervals missing as prescribed. This was an independent local aggregate audit, not a private-source refit or invocation of the exact repository verifier. No protected records were accessed.

## Common-support gate
| Species/range | Original records | Common records before paired-split gate | Final paired common records | Distinct common blocks | Paired splits |
|---|---:|---:|---:|---:|---:|
| CA native |45875|854|844|7|5/6|
| CA introduced |40577|2281|1749|8|5/6|
| CV native |30560|358|357|6|4/6|
| CV introduced |44077|1000|175|5|4/6|

Final paired common support is 2593/86452 (3.00%) CA and 532/74637 (0.71%) CV. The original design required all six paired fold-halves and at least eight distinct supported blocks in each range for intervals. Both fail. Distinguish this two-reference donor-based intersection (annual, monthly and calendar) from the narrower PR227 exact coarsened annual climate strata.

## Low-chroma illustration, no inferential claim
Percentage-point differences in the low-chroma event (introduced minus native), using the fixed symmetric reference and joint annual/monthly donor model. The whole-range comparison on the paired split roster differs from the all-six-split descriptive estimate.

| Species | All-six-split full observed difference | Paired-split full difference | Common-support difference | Support difference | Composition | Conditional residual difference |
|---|---:|---:|---:|---:|---:|---:|
| CA |-7.1695|-5.9198|-7.9404|+2.0206|-4.1673|-3.7732|
| CV |-3.0510|-1.8878|+9.1880|-11.0758|-.0455|+9.2335|

Exact arithmetic: full paired = support difference + composition + conditional residual; common = composition + residual. In CV the sign of the descriptive low-chroma contrast reverses on the very small common support. This illustrates why support selection cannot be treated as adjustment for climate. It is not evidence of positive conditional sorting or an inversion in the biological effect. Reference error remains: same-range joint annual+monthly reference worsens the joint Brier score relative to constant in all four species/range cells. The full 39 endpoints, 5 models, both references and all contrasts remain in the artifacts; the low-chroma example is chosen because it was the already established R4 focal event, not a new test.

## Disposition

Do not infer a causal environmental-composition contribution, an identified climate-independent phenotype shift, or a general failure of climate effects. PR224 does not pass the planned inferential support gate. Retain as a constraint on R4 mechanistic interpretation. No threshold change, new fit or model search. This note is in the synthesis branch (rather than changing the ancestor PR or its frozen run). Original PR224, main, manuscript and all previous analyses remain unchanged.
