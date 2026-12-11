# V14.3 R2 observation-month sensitivity — verified results (2026-12-11)

## Provenance and independent audit

[Run 48717889936](https://github.com/zuizui0223/azami/actions/runs/48717889936), job 149756824392 SUCCESS; actual ZIP16489235756 SHA256 65f87c13f35b40fbd14e422abcd7f6b334270104278b980d8ced2ecfea7ea7d5, all four CRCs pass. Receipt V143_R2_OBSERVATION_MONTH_COMPLETE. Reopened actual PR267 ZIP SHA256 9bf8a6719ea6dd12c2318d8f4ea28b17fed527f2319db560273e3b5ea2372ea5, CRCs pass. Independently joined all36 original coefficients and taxon/crossed interval endpoints; maximum absolute replay error 3.331e-16. All144 coefficient rows and180 paired-change rows unique, 1999 identifiable resamples in each mode for every row, all interval endpoints ordered. All180 paired point differences agree with their model coefficients to 1.111e-16. The exported "supported" flag means identifiable with adequate resampling counts, NOT statistical significance. No new Matérn fit or transplantation to altered outcome support.

## Month overlap and retained climate information

| Grain | Eligible taxa | Cells | Photos | Observed cell-month slots | Cells with >1 month | Weighted shared-month mass | Climate trace retained | Residual BIO15 information retained |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
|1°|63|7117|153843|21438|4837|.945440|.740356|.755474|
|5°|31|814|132998|3993|684|.968368|.768163|.764722|

All eligible taxa have at least two cells sharing a calendar month; minimum represented taxa with shared months across original rarefied draws 40/22. Same-month conditioning removes roughly one quarter of weighted climate information, not a quarter of the records. Climate information here is conditional design crossproduct information, not a sample size or explained variance. Design conditions 5.329270→5.956172 / 8.189759→8.187219. No new cell/threshold selection. Calendar month is a proxy for observation timing, not measured phenology, head-level stage, or actual climate during anthesis.

## Chroma focal results, exact matched design

Point estimates with crossed taxon/geographic multiplier pointwise 95% intervals:
| Model | BIO15 1° | BIO15 5° | P × S 1° | P × S 5° |
|---|---|---|---|---|
| M0 original | .188864 [.040702,.311417] | .203925 [.014837,.326752] | -.096775 [-.183485,.024139] | -.081131 [-.196404,.141482] |
| M1 equal month | .166389 [.029805,.278305] | .113678 [-.092155,.235789] | -.096658 [-.178881,.016570] | -.041684 [-.177731,.161944] |
| M2 same-month support with original cell medians | .195494 [.045338,.299034] | .241220 [.060036,.366951] | -.120954 [-.215578,-.018507] | -.090441 [-.203482,.143203] |
| M3 same-month actual medians | .193915 [.051617,.295174] | .167283 [-.012776,.283747] | -.120002 [-.207959,-.019008] | -.057843 [-.194180,.158399] |

1° primary BIO15 coefficient is preserved (+2.6747% relative to M0); 5° attenuates 17.9683% and its crossed interval includes zero. Focal paired M3-M0 changes +.005051 [-.071642,.086877] and -.036642 [-.128989,.084031]. At matched within-month climate information, changing original pooled cell traits to observed monthly medians (M3-M2) changes BIO15 by -.001579 [-.048015,.055293] and -.073937 [-.156976,.025441]. All focal paired changes include zero. No equivalence or proof of no timing effects.

The negative rainfall product for chroma now excludes zero pointwise under crossed resampling in both M2 and M3 at 1°, but not at 5°. The M2 control already exhibits almost the entire change; M3-M2 product difference +.000952 [-.037936,.036425] at 1°, +.032598 [-.061424,.085371] at 5°. M3-M0 product difference -.023228 [-.099259,.024191] and +.023288 [-.069428,.087853]. Therefore the new fine-support interval is associated with changing the supported climate comparisons/weights through calendar-month conditioning, not demonstrated to result from biological seasonal change in chroma. Not independent confirmation or a significant between-model change. No new multiplicity adjustment was applied. Preserve original interaction nonconfirmation, curvature/geographic robustness failures and all prior water-deficit nulls. Under M3 at 1°, illustrative original-scale BIO15 derivatives at P=-1,0,+1 are .313917,.193915,.073913; no conditional slope intervals from these aggregate summaries alone, and no dry-only effect claim.

## Other endpoints and all pointwise exceptions

At M3 1° the four crossed intervals excluding zero are BIO15-chroma and P×S-chroma above, annual precipitation-angle +.150515 [.022780,.272756], and radiation-chroma -.146778 [-.327528,-.008408]. Radiation-angle -.144053 [-.311690,.009166] does not exclude zero. No M3 coefficient at 5° has a crossed interval excluding zero. These are post hoc pointwise results, not new familywise confirmation. Across all four specifications the number of crossed pointwise intervals excluding zero at 1° is 3/3/4/4 and at 5° 1/0/1/0 (M0/M1/M2/M3 order).

Four of the 180 paired crossed pointwise intervals exclude zero: 1° M1-M0 radiation-outline -.046286 [-.105989,-.003450]; 1° M3-M2 temperature-angle +.068118 [.000066,.127707]; 5° M3-M2 annual-rain-angle -.123785 [-.293196,-.000062]; 5° M3-M0 annual-rain-angle -.145998 [-.325421,-.006761]. No multiplicity-controlled interpretation. Preserve all directions and nulls.

## Interpretation and manuscript handoff

A calendar-month sensitivity of the original regional design retained a positive precipitation-seasonality–chroma association at the finer support after comparing same-taxon observations within the same month (beta = 0.194, crossed 95% interval [0.052, 0.295]); the corresponding coarse-support interval included zero. Paired coefficient changes were imprecise. A negative precipitation-by-seasonality product emerged in finer-support pointwise intervals under month-conditioned weighting, including the control using unchanged pooled cell phenotypes. Consequently, this sensitivity does not establish that month-specific changes in chroma generate the interaction. Observation dates do not measure flowering stage, true anthesis, or pollinator activity. Together with the prior water-deficit tests, the results constrain two candidate explanations without identifying the ecological mechanism.

Retain adopted five-predictor R2 unchanged and the six-, seven-, eight-predictor and month sensitivities as supplementary exploratory evidence. Do not infer water stress, pollinator mediation, or adaptation from the persistence of the association. Further source-based mechanism analysis should first establish actual independent pollinator information for the native taxa and regional/seasonal support, rather than fit arbitrary new climate covariates. No new mechanism fit, main merge, Word manuscript edit, R1 or Part II change.
