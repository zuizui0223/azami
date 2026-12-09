# R2: all-axis all-trait observed matched composition — 2026-12-09 JST

Successful run [48253929853](https://github.com/zuizui0223/azami/actions/runs/48253929853), source d2c8d35f903c7347126a7304318c2abdfcc1e295, job 148130862527. Artifact 16258594918, 24429 bytes; runner SHA256 09cb98b13131d12d2d1ef3138151a2824f9bbf94f9754561d1eeafac45d8f2d0. Archive retrieved, log-precision tables checked; local independent hash/CRC not asserted here. All six original PR197 rain/angle90 point estimates and four difference interval limits replayed. 157822 records/242 candidate taxa, 155664 exact taxon-locations; all five design gates passed. All 300 effects and 20 covariate balance rows retained.

| Axis | Matched taxa | Pairs | Observations | Median distance km | Median focal contrast (native global SD) | Retained fraction of qualifying sites |
|---|---:|---:|---:|---:|---:|---:|
| annual_rain | 53 | 3871 | 7805 | 8.76 | 0.047 | 5.16% |
| mean_temperature | 56 | 3418 | 6902 | 9.73 | 0.212 | 4.62% |
| radiation | 59 | 3744 | 7579 | 4.47 | 0.134 | 4.97% |
| temperature_seasonality | 48 | 1960 | 3950 | 12.10 | 0.066 | 2.63% |
| precipitation_seasonality | 52 | 2470 | 5031 | 17.73 | 0.090 | 3.31% |

All four signed covariate imbalances per axis <=.066 global SD. This is a local overlap contrast, not a population-wide response or a causal effect. Only two of 150 equal-taxon pointwise intervals excluded zero: rain/outline q10 exceedance -.033078 [-.060836,-.010265], radiation/chroma q30 exceedance +.049392 [.004267,.095213]. Neither survives the descriptive simultaneous envelope. Equal-pair pointwise intervals: 0/150; simultaneous envelopes 0/150 for either weight. No new calibrated significance test, no selective knot or weighting. 

Key descriptive examples: rain/angle mean +.006934 SD [-.130431,.162775], q80 exceedance +.006647 [-.042431,.061328]; rainfall high-side versus low-side original 90-degree probability unchanged from PR197. Precipitation seasonality/chroma mean -.048954 SD [-.178368,.076154], q20 exceedance +.020873 [-.036985,.061319], q80 exceedance -.036439 [-.079338,.011473]. q20 lower-tail probability is the negative of the exceedance contrast, so the latter pattern suggests smaller tails but is uncertain, not an established variance reduction. Radiation/chroma mean +.064088 SD [-.038704,.173805]. All 15 q80 equal-taxon contrasts include zero. All pointwise mean effects under both weights include zero.

The matched design is deliberately stringent and retains only 2.63–5.16% of candidate sites in the qualifying taxa; median focal differences 0.047–0.212 global SD. Results cannot exclude broader-scale associations or establish equivalence. Preserve V14.3 and PR197. No further matching/caliper/threshold search. Three marginal probability/mean jobs from run 48253409165 remain in progress at this checkpoint. No result claimed for them. Part II and main unchanged.
