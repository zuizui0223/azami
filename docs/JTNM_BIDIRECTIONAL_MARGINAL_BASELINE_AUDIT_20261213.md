# Part II — JTNM bidirectional marginal-baseline audit (2026-12-13 JST)

## Scope and execution

Author continuation of the two-sided ITV–niche question. No new model, outcome-selected climate predictor, new permission, or protected-source restoration. Original S2 161089 observations; fixed record-weight joint continuous three-trait KDE, annual PC3 or BIO15, raw coordinates/200km/full WCVP measures from PR236. Actual immutable artifact 16484130530 downloaded from run48701603034; SHA256 5607d7d0eb608195f425a0f01d84edde6d6e939db628770cdad8f2bed4460106, both members CRC pass, COMPLETE 12/12. Local executable audit ran 1002 synthetic cases and all 12 empirical aggregate rows, max identity error 1.9984e-15; two executions byte-identical. Not an independent raw-data fit. This branch is stacked on PR236, does not alter its estimates, Part I, main or the reporting lock.

## Why the two directions are not competing explanations

Let P,Q be native and introduced joint distributions of environment E and trait vector T. Define dE=TV(P_E,Q_E), dT=TV(P_T,Q_T); alphaE=1-dE, alphaT=1-dT. F is the mean TV of P(T|E),Q(T|E) on normalized common E mass, R the reverse mean TV on normalized common T mass. Let SF,SR be corresponding pooled matched-marginal TVs. If BOTH joint distributions factor as their own independent marginals, F=dT, R=dE, SF=dT, SR=dE. Thus even independence allows a large R-F. Subtract this marginal-only reference: eF=F-dT, eR=R-dE. Exactly R-F=(dE-dT)-(eF-eR). Also eF=(F-SF)+(SF-dT), analogously for R. The first term is cancellation in the signed conditional density difference upon pooling; the second compares matched and unmatched marginal TVs. Neither excess is a pure dependence statistic or causal effect; it can be negative. Fixed marginal scales and different conditioning measures remain. Do not interpret eF/eR as relative ecological control.

## Results

All 12 point excess gaps eF-eR positive; all 12 lower endpoints remain positive when intersecting the archived simultaneous numerical bounds for C with deterministic bounds and dividing by alpha (then lower forward minus upper reverse). All 12 forward excess lower endpoints positive; 9/12 reverse excess lower endpoints positive. Numeric uncertainty, not ecological sampling CIs.

|Species|Background|Climate|dT|dE|eF|eR|eF-eR numerical lower–upper|
|---|---|---|---:|---:|---:|---:|---:|
|CA|raw|BIO15|.045228|.309509|.006720|.000989|.005731–.005731|
|CA|200km|BIO15|.054538|.354647|.006386|.000645|.005741–.005741|
|CA|full|BIO15|.052948|.353058|.007802|.000978|.006823–.006823|
|CV|raw|BIO15|.062393|.342285|.018714|.003558|.015156–.015156|
|CV|200km|BIO15|.069798|.445944|.010376|.001294|.009082–.009082|
|CV|full|BIO15|.068747|.458091|.010905|.001726|.009179–.009179|
|CA|raw|PC3|.045228|.751983|.053867|.002832|.000142–.094350|
|CA|200km|PC3|.054538|.594576|.048818|.004583|.008923–.073843|
|CA|full|PC3|.052948|.587409|.047583|.005674|.007044–.072134|
|CV|raw|PC3|.062393|.619532|.061607|.008615|.015971–.087525|
|CV|200km|PC3|.069798|.389365|.060274|.010799|.022296–.076354|
|CV|full|PC3|.068747|.409717|.057468|.014924|.014810–.070277|

CA raw PC3 lower endpoint is close to zero; do not call this statistical or biological robustness. Use the exact marginal TVs in this same JTNM archive; other D1 background-standardized TVs use a distinct implementation/measure and must not be substituted.

PC3 F-SF .042938–.050433 vs R-SR .002917–.014519. Thus greater conditional contrast above the marginal-only reference is associated in large part with cancellation when pooling climate-specific trait distributions. Across all 12, |SR-dE| <=.0011961: standardizing observed trait composition changes the reverse pooled climate TV little under this estimator. This is consistent with PR218 C/D1, but not an independent dataset. 

Joint TV exceeds marginal climate TV by .003887–.011176 (BIO15 exact) and .003913–.020769 (PC3 point estimates; CA numerical lower endpoints zero). Under the independence reference, joint product TV is bounded by max(dE,dT) and dE+dT-dE*dT. No observed joint-TV lower bound exceeds this upper bound (0/12); these marginal bounds alone do not identify dependence change. Exact conditional rank/dependence analyses in PR236 remain separate and their smoothing/sampling limitations are retained.

## Relation to latest geographic and environmental opportunity tests

- PR294 completed, run49042990667: 309/333 common-geographic contexts trait TV<climate TV (96/96 hard,213/237 soft); climate-defined band assignment structurally favors climate separation, so no independent test. Continuous CV North America exterior/core chroma mean negative raw to positive matched all33 supported contexts, common mass .115424–.185594. Not a global/local invariance claim.
- PR293: biome-specific recipient opportunity accounts for part of climate-distribution discrepancy under observed biome weights (not causal). PR295/296 land-use/background analyses show support failures and heterogeneous/non-general improvements. PR297 seasonal opportunity was not yet verified at this audit.
- The two questions: (A) what changes in phenotype distribution, including signed direction, dispersion, frequencies, and their cancellation; (B) how occupied climate differs even among similar phenotypes. They can coexist. An asymmetry of raw conditional TVs is not a measure of which direction dominates biological causation.
- Next method target, not executed: joint conditional comparison on pre-fixed common geographic support plus same-depth native leave-region-out calibration, compare F-dT and R-dE and their cancellation terms on identical roster/kernel. Separate climate exposure opportunity and image-stage/detection limits. No new predictor search, no claim of causal trait selection, physiological tolerance, genetics, or independent introductions. Prior all-five-dimensional support failures remain.

## Minimal reproduction of the empirical arithmetic

Given the original archive, the following standard-library script recalculates the principal diagnostics without raw data.

```python
import csv, io, zipfile, hashlib
path = "jtnm-joint-16484130530.zip"
assert hashlib.sha256(open(path, "rb").read()).hexdigest() == "5607d7d0eb608195f425a0f01d84edde6d6e939db628770cdad8f2bed4460106"
with zipfile.ZipFile(path) as z:
    assert z.testzip() is None
    rows = list(csv.DictReader(io.StringIO(z.read("summary.csv").decode())))
assert len(rows) == 12
for r in rows:
    v = lambda k: float(r[k])
    def excess(x):
        a, d = v(x+"_alpha"), v(x+"_D")
        lo = max(v(x+"_C_numeric_lower"), v(x+"_C_deterministic_lower")) / a - d
        hi = min(v(x+"_C_numeric_upper"), v(x+"_C_deterministic_upper")) / a - d
        return v(x+"_conditional_TV")-d, lo, hi
    f, fl, fu = excess("forward")
    g, gl, gu = excess("reverse")
    assert abs((v("reverse_conditional_TV")-v("forward_conditional_TV")) -
               ((v("reverse_D")-v("forward_D"))-(f-g))) < 2e-12
    print(r["species"], r["background"], r["climate_domain"], f, g, fl-gu, fu-gl)
```

No manuscript adoption or main merge.
