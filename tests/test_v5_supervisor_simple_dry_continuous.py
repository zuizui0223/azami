import numpy as np
from analysis.v5.supervisor_simple_dry_continuous import simple
def test_continuous_dry_slope():
    rng=np.random.default_rng(13)
    g=np.repeat(np.arange(10),30)
    x=rng.uniform(5,50,len(g))
    y=40-.2*x+np.repeat(rng.normal(size=10),30)+rng.normal(size=len(g))*.1
    r=simple(x,y,g)
    assert r["status"]=="estimated" and abs(r["beta"]-2)<.05
    assert r["p_score"]<.05 and r["raw_spearman_dry_rho"]>0
def test_support():
    x=np.arange(10.)
    assert simple(x,x,np.zeros(10))["status"]=="insufficient_support"
