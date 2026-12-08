# Part I same-product CHELSA observation-month sensitivity — verified results (2026-12-08 JST)

[Run 47962914515](https://github.com/zuizui0223/azami/actions/runs/47962914515), job 147129575691, source commit 3b161b35952ed66056ea0cbd7a16e6c30070e110. Success: 5 source-free tests, exact historical S1 authentication, 36 monthly CHELSA v2.1 rasters and all 12 fits. Aggregate artifact 16126391715 (66020 bytes), independently downloaded ZIP SHA256 134d2fee58ea6f30b66b4dfc47031417be80874af64c032d8d6b9182e6525d37 matches API, CRC passed. All 180 unique signed rows, independently recomputed four Holm45 families (maximum discrepancy 1.12e-16), among-minus-within arithmetic (maximum discrepancy 1.12e-16). Identical receipts for all three traits and all 36 distinct source layers; 7,616,430,057 raster download bytes in total, 195923 finite original eligible-union observations in each monthly layer. Complete coverage: angle 244/170066, chroma 244/186439, outline 243/176048, joint 242/157822; no loss of observations or taxa. Same original sites, no cells, no minimum sample cutoff, mapped historical sections retained, unmapped taxa retained. Existing failed WorldClim recovery runs 47960624919/47961877579 remain distinct, not biological nulls.

## Annual reconstruction audit
Received monthly rasters have pr scale .1/offset 0, kg m^-2 month^-1; tas scale .1/offset 0, K converted to C; rsds scale 1/offset 0, W m^-2. Annual derived/reference equal-taxon weighted joint correlations:
|Axis|r|Original SD / derived SD|RMSE after documented physical conversion|
|---|---:|---:|---:|
|rain|.999999969282|11.99987273|.546026 mm/year|
|mean temperature|.999989098297|.99987035|.028817 C|
|radiation|.999996271930|.10000419|not certified physical units|
|temperature seasonality|.999999994140|100.00006115|not certified physical units|
|precipitation seasonality|.999999405558|100.00019854|.028936 CV percentage points|

The rsds and temperature-seasonality near-constant factors (.1 and 100) are empirical scale relationships, not newly certified physical unit conventions. They do not affect standardized predictor relationships. For the three documented comparisons, RMSE/original SD .000471/.004709/.001090. No annual-vs-month comparison confounded by a different climate product or subset. Joint monthly SD relative to annual SD: rain 1.4442, mean temperature .7979, radiation 1.6344; correlation with annual .8122/.5729/.5375. Window temperature and rainfall variability SD ratios .4922/.7616; correlations with annual .5859/.4610. The same derived-annual reference z-scale is used in derived annual, photo-month and antecedent-window specs. Contrasts across specs are descriptive paired-design differences, not formal tests of the difference between two fitted slopes. The original annual matched refit uses its original scale; fixed order seed differs from primary annual model; keep previously frozen main specification, don't replace primary by a sensitivity refit.

## All three traits: annual derived vs observed-month vs observed-month with 3-month variability
Each cell: within / among / among-minus-within. * = Holm45<.05 within its spec. + following number = unadjusted p<.05 only. Actual month is observation month; 3-month variation is in climatological monthly normals, not observed weather, verified anthesis or interannual variation. For the last two columns of variability axes the 3-month window uses a distinct construct; rain SD divided by annual mean monthly rain (not BIO15).
|Trait|Axis|Derived annual|Observed month|Antecedent window|
|---|---|---|---|---|
|angle|rain|+.0129 / +.1210* / +.1081*|-.0009 / +.0345 / +.0354|-.0012 / +.0332 / +.0344|
|angle|temperature|+.0276 / -.0283 / -.0559+|+.0010 / -.0919+ / -.0929+|+.0102 / -.0885+ / -.0987+|
|angle|radiation|-.0331 / +.0094 / +.0425|-.0364+ / -.0537+ / -.0174|-.0429* / -.0430 / -.0001|
|angle|temperature variability|-.0064 / -.0029 / +.0035|-.0191 / -.0137 / +.0054|+.0068 / -.0904 / -.0972|
|angle|rain variability|-.0286 / +.0500 / +.0786|-.0319 / +.0484 / +.0803+|-.0276* / +.0397 / +.0673|
|chroma|rain|+.0441+ / -.1368+ / -.1809*|+.0736+ / -.1382* / -.2118*|+.0811+ / -.1381* / -.2192*|
|chroma|temperature|-.0360+ / +.1385+ / +.1745+|+.0383 / +.1551+ / +.1168|+.0454 / +.1591+ / +.1136|
|chroma|radiation|-.0145 / -.3228* / -.3083*|+.0504+ / -.2164* / -.2668*|+.0462+ / -.2032* / -.2494*|
|chroma|temperature variability|-.1108 / -.0488 / +.0620|-.0587 / -.0591 / -.0004|+.0390 / -.1468 / -.1858+|
|chroma|rain variability|+.0436 / +.1048 / +.0612|+.0210 / +.0219 / +.0008|+.0186 / +.0841 / +.0655|
|outline|rain|+.0270 / -.0270 / -.0540+|+.0218* / +.0346 / +.0128|+.0219+ / +.0329 / +.0110|
|outline|temperature|+.0087 / +.0128 / +.0041|+.0110 / +.0783 / +.0673|+.0181 / +.0821 / +.0640|
|outline|radiation|-.0210+ / +.0079 / +.0290|+.0020 / +.0330 / +.0310|-.0020 / +.0274 / +.0295|
|outline|temperature variability|+.0402+ / +.0041 / -.0360|+.0317+ / +.0128 / -.0189|+.0230 / +.0257 / +.0027|
|outline|rain variability|+.0177 / -.0324 / -.0501|+.0085 / -.0182 / -.0267|+.0038 / +.0269 / +.0231|

Holm-supported counts: original annual matched 5/45, derived annual 5/45, observation month 5/45, antecedent window 6/45. All twelve models converged and all fixed-covariance delete blocks valid; high condition numbers for antecedent window (343.25 angle, 171.98 chroma, 184.20 outline) and between-start objective gaps for angle annual (~220–252) and outline (~13–17) mean no global optimum certification. Chroma observed-month and antecedent-window two-start objective gaps <.001, no boundaries. Different covariance fits and scales cannot certify biological effect-size changes merely from different significance; this is sensitivity on the same observations, not independent replication.

## Interpretation and scope
- Rain–chroma among slope remains ~-.138 across derived annual/photo-month/window, and the contrast among-minus-within is -.180860 [-.268388,-.093333], Holm .003009; -.211762 [-.300485,-.123039], .000231856; -.219214 [-.302661,-.135768], .0000283564. Monthly among coefficient -.138152 [-.211128,-.065176], Holm .0106435; window -.138114 [-.206985,-.069243], .00477676. Within monthly +.073610 [.024215,.123005], Holm .149793; window +.081100 [.023320,.138880], .237375. The among association is robust and cross-level difference supported; don't claim a proven positive within-species association after multiplicity. The stronger contrast point estimate does not establish statistically different contrasts across annual/monthly models.
- Annual BIO15 analogue among +.104791 [-.019263,.228845], within +.043637 [-.014512,.101787]; controlling the three observed-month means while retaining the identical annual CV yields among +.021879 [-.129401,.173159], within +.021036 [-.043873,.085945], contrast +.000843 [-.160274,.161960]. Window rain variability also unsupported. This weakens a general precipitation-seasonality/chroma story; cannot attribute attenuation exclusively to monthly precipitation rather than temperature/radiation/model changes. Earlier cell-pair estimands remain historical.
- Annual rain–angle among +.120978 [.068791,.173166], Holm .000412; photo-month +.034530 [-.019177,.088236], Holm 1. Window +.033222 [-.014761,.081204], Holm 1. Evidence is for annual climatic-niche association, not direct rain-on-flower protection. Within window rain variability negative -.027621 [-.044075,-.011168], Holm .045536, small and secondary. Angle window radiation negative within -.042858 [-.065951,-.019765], Holm .013888. Outline within monthly rain +.021820 [.010552,.033087], Holm .007971; window .021885 [.004182,.039588], Holm .566527. Do not promote secondary associations as central.
- Chroma radiation among and among-minus-within remain negative across all specs, even after observation-month adjustment; positive within-month coefficient is pointwise only. This does not distinguish illumination-dependent photo error from ecology. Mean-temperature among positive nominal in all specs; within changes direction and among-minus-within no longer supported in observed-month/window. Matched annual refits give borderline corrected temperature contrast (> .05); retain primary frozen annual result with qualification.
- Prioritize rain/chroma cross-level result and annual rain/angle association as the biologically interpretable focal comparison. No new causal connection to introduced-range frequency redistribution. Annual seasonality lacks robust support; no further month/window specification search. Photo stage/measurement and molecular phylogeny limitations remain. No main, Part II, manuscript or data-disclosure changes. 
