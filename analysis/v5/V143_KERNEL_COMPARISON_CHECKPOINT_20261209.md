# Regional-support comparison checkpoint (2026-12-09 JST)

Do not adopt PR202 or PR203 at this stage. Historical V14.3 fixed regional estimand remains the reference; all alternatives are reported rather than choosing the model that recovers significance.

## Verified existing aggregate evidence

| Design | Eligible taxa | Region units | Records | Annual rain–angle beta [pointwise interval] | BIO15–chroma | Radiation–chroma |
|---|---:|---:|---:|---|---|---|
| Historical 1°, regional covariance | 63 | 7117 | 153843 | .117065 [.004679,.229450] | .205943 [.089850,.322036] | -.090624 [-.246543,.065294] |
| Historical 5°, regional covariance | 31 | 814 | 132998 | .182860 [.000692,.365028] | .226287 [.063301,.389274] | -.122855 [-.326547,.080838] |
| Fixed 8 km, replicated support | 64 | 18036 | 109189 | .043670 [-.120906,.212115] | .149845 [-.147168,.452403] | -.006154 [-.178974,.178091] |
| PR202 adaptive support | 55 | 6521 | 147261 | .094049 [-.070714,.258813] | .191385 [.001569,.381201] | .124735 [-.125547,.375016] |

8 km intervals are crossed taxon and geographic-block multiplier intervals, **not** the Matérn conditional intervals. Their differences cannot be attributed to aggregation alone. Verified downloaded ZIP 16212810299 from run 48153403868, SHA256 a0db54b1bbf098859e2d2d3da442ff83d11ca96683b3527b8e00b244a11025c1; all six members pass CRC. The replicated-all taxon-only intervals are rain–angle [-.101794,.178563], BIO15–chroma [-.132702,.437265]. On all occupied 8 km cells of the same 64 taxa (55133 cells, 154924 records per fixed support document), crossed intervals are rain–angle .093046 [-.040217,.206545] and BIO15–chroma .121245 [-.032364,.280684]. No re-estimation.

Historical point/interval values from the fixed covariance replay archive 16262840991, run 48259657430 (SHA256 8928fda403c29fcadf93231ec23f9f36e1cb78cadfc92665152ff7c0a2c7c4c6, CRC passed); that verification is conditional on frozen covariance. The full refit 48258492084 failed its prespecified numerical gate. Adaptive values from PR202 run 48260084283, archive 16262217691 (SHA256 fdbbafc0d98f81dd9580129b7c3d1909396e83822dfb3429fb1c4cf7657f363e, CRC passed). Historical Holm30=0/30 and the rain-angle block sensitivity remain controlling limitations.

## Reading PR203, once its fixed run finishes

- Three matched scopes must have identical source records, taxon intersection, fixed common 1-degree z reference and sector/section labels. Compare region counts and pair participation as well as all 15 estimates and model intervals. Separate estimation on each support does not yield an inferential paired contrast; no difference test from overlapping individual intervals.
- Kernel calibration compares common anchors at all four radii. Inspect trait split RMSE, climate heterogeneity, secondary observer split, coverage, chosen radius and retained records. Note anchor selection and nonoverlap can favor densely recorded taxa; a selected radius is an operational tradeoff, not a biological scale estimate. No additional radius candidates or thresholds after inspecting regression outcomes.
- Check the fit receipt and all 15 endpoint keys per supported scope, convergence, multi-start gap and boundary diagnostics; unsupported scopes are not zero effects. Compare kernel and matched slopes only descriptively (different scale and roster). Distinguish numeric pointwise support from corrected inference.
- Do not replace the historical model based on the number of positive intervals. Method adoption requires independent measurement validity and demonstrated sampling/reliability improvement; neither is established by a significant slope alone. If matching/calibration support is weak, retain alternatives as sensitivities and stop the scale search.

Current PR203 run 48263559422 has passed synthetic tests and source-archive checks and is still in the private recovery/support stage as of this checkpoint. No new empirical coefficients inspected yet. This documentation-only commit does not trigger another fit.
