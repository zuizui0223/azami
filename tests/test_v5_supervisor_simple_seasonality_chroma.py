import numpy as np
from analysis.v5.supervisor_simple_seasonality_chroma import simple
def test_continuous_seasonality():
    rng=np.random.default_rng(15)
    g=np.repeat(np.arange(10),30)
    x=rng.uniform(10,80,len(g))
    y=20+.1*x+np.repeat(rng.normal(size=10),30)+rng.normal(size=len(g))*.1
    r=simple(x,y,g)
    assert r["status"]=="estimated" and abs(r["beta"]-2)<.05 and r["p_score"]<.05
    assert r["raw_spearman_rho"]>0
    assert simple(x,-y,g)["beta"]<0
def test_low_support():
    x=np.arange(10.)
    assert simple(x,x,np.zeros(10))["status"]=="insufficient_support"
