import numpy as np
from analysis.v5.supervisor_whole_introduced_seasonality import fit
def test_whole_range():
    rng=np.random.default_rng(137)
    g=np.repeat(np.arange(12),30)
    x=rng.uniform(5,100,len(g))
    y=30+.1*x+rng.normal(0,.3,len(x))
    r=fit(x,y,g)
    assert abs(r["beta"]-2)<.1 and r["p_score"]<.05
    assert abs(r["within_beta"]-2)<.1
