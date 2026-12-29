# Why the combined measurement update weakened R2 annual rain × angle (1°)

Primary original statistical workflow unchanged. Point-estimate diagnostics only, no selection of significant configurations and no new p-values. Both GitHub Actions runs completed successfully, reproducing all four previously archived full-panel angle estimates across all five climate axes.
- Support decomposition: run 52431167533, artifact 18105414441, SHA256 32cc9698352e58aa38c4798fd0c4fb29cc5b6c4cf184d22986616697089fc678.
- Draw decomposition: run 52431561115, artifact 18107302287, SHA256 ace1f2d7ff5b8f461361747a7cde1ea2d93b0850805200668a71c9e6676d0212.
Both archive digests and ZIP integrity verified.

## Membership changes
Common source observations 149022; old-only 8800; final-only 9585. Among final-only: 1662 rescued by chroma update alone, 4978 by outline update alone, 2945 require both. 138 observations rescued by outline-only are not eligible in the final panel; this explains why the earlier lower-bound count 2807 is not exact. Both separate rescue groups added together already give beta .04407 (63 taxa), before the 2945 both-required observations are included. Therefore those 2945 are not the primary isolated cause.

## Ordered support decomposition (annual rain)
| Stage | Beta | Delta |
|---|---:|---:|
| Original full | .117065 | — |
| Shared core | .113176 | -.003889 |
| New angle cell medians, fixed climate projection & scale | .101345 | -.011831 |
| New climate values and standardization, fixed common cells | .105416 | +.004071 |
| New cells within shared 62 taxa | .090577 | -.014839 |
| New qualifying taxon, actual sorted 63-taxon projection | .045640 | -.044937 |

The final stage introduces one newly qualifying taxon relative to the common core, 9 cells and 40 observations. It accounts for roughly 63% of the original-to-final point-estimate decrease along this particular diagnostic path. This is NOT the biological effect of the added taxon.

## Exact draw-sequence diagnosis
The historical projection uses one sequential RNG and 24 shared 8-cell draws. The newly qualifying taxon is at position 1 in sorted order. Consequently 1486 / 1488 existing-taxon draw cell sets change (99.87%). An explicit-draw implementation reproduced the historical 62- and 63-taxon estimates exactly. The diagnostic preserves all 24 draw lists for the 62 existing taxa and the added taxon's actual 63-taxon draw list.

| Step | Beta | Delta |
|---|---:|---:|
| 62 taxa, original scaling and draw lists | .090577 | — |
| 62 taxa, scaling computed from 63 taxa, fixed draws | .090672 | +.000095 |
| 63 taxa, existing 62 draw lists preserved | .095810 | +.005139 |
| 63 taxa, actual historical sequential RNG | .045640 | -.050170 |

The abrupt fall is primarily sensitivity to the sequential RNG's changed allocation of rarefaction draws, not a direct negative effect of adding the newly qualifying taxon. New cell medians/support also contribute. This is a numerical, data-support sensitivity diagnostic; it does NOT establish that the old or frozen-draw estimate is more biologically correct, nor does it establish significance. The 63-taxon preserved-draw value is not the primary estimate. A prospective robustness assessment should use prespecified taxon-keyed stable draws and/or many fixed independent rarefaction schedules and report the complete distribution across all climate/trait combinations, without selecting a significance-maximizing seed. No paper/main/measurement selection changed.
