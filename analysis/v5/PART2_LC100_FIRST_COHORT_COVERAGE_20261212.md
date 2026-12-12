# LC100 initial empirical coverage checkpoint — 2026-12-12 JST
Original run48944013828, job150535448047, completed failure at 07:38 UTC. Actual completed job log confirms all raster download and checksum gates passed: code818e2c7b download_raster() asserts exact bytes7262041349, official MD5 129da8d091706d52e98e4d253a49a1ba, raster geometry, nodata and public pixel values before local sample. The log reached both CA sampling stages. Full-file hash not independently recomputed locally; source receipt was not uploaded because the job failed before final aggregation.
Unweighted CA records:
| arm | source | inside raster | unique eco | valid point | valid 3x3 | point percent | 3x3 percent |
|---|---:|---:|---:|---:|---:|---:|---:|
| native |45875|45875|45211|45690|45702|99.596730|99.622888|
| introduced |40577|40577|39968|40440|40438|99.662370|99.657441|
Overall point 86130/86452=99.627539%. Counts read directly from actual run logs; percentages independently calculated. These are unweighted coverage, not the prior sPlotOpen adjusted-mass estimates or the new >=90% weighted support gate.
The actual traceback at compute line143 is exactly the previously identified inherited scale collision: TypeError: dict() got multiple values for keyword argument 'scale'. This is not a download failure or a biological result. Cleanup succeeded; no per-observation data or aggregate results retained/uploaded. CV not yet sampled in this run.
Revised run48947755840, job150548402018, at cdb0efac: dependency setup and expanded actual compute-path synthetic test step SUCCESS, including the all-year/2019 and empty-arm cases. No additional synthetic-only job was started; the exact revised repository code ran in its existing workflow. Restoration in progress at checkpoint. Full empirical rerun pending; no new vegetation association or competition inference. No changed scientific conditions, no extra predictors, Part I/main/manuscript unchanged.
