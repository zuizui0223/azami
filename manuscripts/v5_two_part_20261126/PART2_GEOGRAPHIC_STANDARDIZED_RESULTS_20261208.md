# Part II — geographically standardized final bridge, verified 2026-12-08

Run [47957075048](https://github.com/zuizui0223/azami/actions/runs/47957075048), commit dabba2d4cfea7fd71e42ac6c4ba650fc1510625a, completed successfully. Artifact 16122387381 (46222 bytes), SHA256 a2c48531d2a0f978e7302995933b28311b10228e4fbb5e383976a02d5c44bffc, verified against actual downloaded ZIP; CRC passed. Independent local aggregate checks of 90 geometry rows, 30 contrasts, 144 half estimates, 1791 bootstrap rows, 12 support/interval rows, 4 PCA rows and 18 local rows passed: set identities, common native cutoff/volume/mass, contrast arithmetic, all 199 synchronized draws in each of 3 supported scopes, quantile reconstruction, classification and local count partitions. Minimum volume ESS 595.33, max importance mass discrepancy .0198162, max sharing difference between MC halves .029453. No new p values, no protected record export, no independent ecological replication.

## Same-record geographically weighted geometry
Full original observations, equal occupied-cell mass within each group, same native raw scales, h=.5 and HDR95. 3D climate and 3D trait comparison is on the same observations; all groups selected for novelty in climate, not a random-label test.

| Species / boundary / grain / scope | Novel records | 5D climate share | 3D climate share | 3D trait share | Trait minus climate3 |
|---|---:|---:|---:|---:|---:|
| CA raw degree1 pooled | 10182 | .305555 | .565484 | .992044 | .426560 |
| CV raw degree1 pooled | 13536 | .214937 | .368780 | .937227 | .568447 |
| CA raw degree1 south | 339 | .235270 | .409103 | .915220 | .506117 |
| CV raw degree1 south | 2399 | .114502 | .230316 | .913336 | .683020 |
| CA raw area100km pooled | 10182 | .307649 | .593820 | .992255 | .398434 |
| CV raw area100km pooled | 13536 | .218378 | .362277 | .946007 | .583730 |
| CA geographic degree1 pooled | 359 | .094027 | .218021 | .894979 | .676958 |
| CV geographic degree1 pooled | 7843 | .156108 | .300855 | .939508 | .638653 |
| CA geographic degree1 south | 146 | .148480 | .252135 | .794601 | .542466 |
| CV geographic degree1 south | 1651 | .063370 | .149449 | .912069 | .762620 |

Primary fixed raw boundary, geographic-weighted 3D trait-minus-climate difference conditional 97.5% block-bootstrap intervals: CA pooled [.166995,.758587], CV pooled [.398055,.749337], CV south [.519624,.932901]. All 199 draws per supported group. CA south only two introduced blocks, descriptive; all sensitivity geometries descriptive. No direct comparison of species or hemispheres. Under geographical PCA boundary, CA raw/new D .528807/.533749, outside-native mass .302169/.266554; CV .572085/.496615, outside mass .305459/.436584. Novel classification changes sharply: CA 10182→359, CV 13536→7843; do not present the same-cohort weighting and changed-boundary estimates as interchangeable. High sharing survives both target definitions; prior observation-weighted geometry remains a different estimand. The central biological interpretation remains high native floral repertoire representation despite novel climatic occupancy; no proof of adaptation, convergence, genetic standing variation or lineage history.

## New fourth-boundary R4 shape diagnostic
Local geographic target (same destination/100km support and shared stratum/class weights as controlled aggregation). CA 3954 analogous +342 novel; CV 10220+5753. Fixed native raw standardized traits, linear and quadratic terms jointly with other traits.

| Species | Trait | b | c | Lower / middle / upper frequency difference (pp) |
|---|---|---:|---:|---|
| CA | chroma | .523625 | -.005438 | -3.719914 / -17.835969 / +21.555884 |
| CA | angle | -.120365 | -.142677 | +11.300753 / -8.777885 / -2.522869 |
| CA | outline | .301635 | -.066617 | -.794193 / -10.379336 / +11.173529 |
| CV | chroma | -.037028 | -.056346 | -2.382127 / +4.333301 / -1.951174 |
| CV | angle | -.130377 | .078585 | +1.688686 / -3.133877 / +1.445191 |
| CV | outline | .121573 | .047550 | +2.743982 / -12.409814 / +9.665832 |

CV chroma now has negative curvature and decreased lower/upper tails under all four fixed climate definitions, with fitted interior peaks -0.3286 to +0.2341 native SD from median; positive curvature for CV angle and outline in all four geographic-weighted point estimates, but direction and tails vary and prior raw record-weighted angle curvature is negative. CA chroma has positive slope in three of four definitions, fourth density-surplus essentially flat; geographic boundary has near-linear positive tilt and high tail +21.56 pp. CA is not a proven directional-selection response. All local weighted shape coefficients and frequency differences descriptive, not fitness gradients or confirmed trait-specific selection. The candidate stabilizing-selection-like central representation of CV chroma is stronger than the disruptive-like angle/outline candidates, not a claim of stabilizing selection itself. See PART2_SELECTION_MODE_DIAGNOSTIC_20261208.md for literature and fixed uncertainty analysis. New uncertainty implementation committed 4f13654a528293498208f5f77c4de7fb2f031b9e; workflow creation was blocked by tool safety check, not executed; no new uncertainty estimates. Do not present as completed. Manuscript/poster/main unchanged.
