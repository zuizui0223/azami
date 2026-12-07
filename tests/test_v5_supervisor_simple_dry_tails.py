import numpy as np
from analysis.v5.supervisor_simple_dry_tails import simple
def test_simple_dry_gradient():
    rng=np.random.default_rng(312)
    g=np.repeat(np.arange(10),30)
    x=rng.uniform(0,1,len(g))
    y=20+8*x+np.repeat(rng.normal(size=10),30)+rng.normal(size=len(g))*.2
    r=simple(x,y,g)
    assert r["status"]=="estimated" and r["beta"]>0 and r["p_score"]<.05
    assert r["raw_spearman_rho"]>.6
    assert simple(x,-y,g)["beta"]<0
def test_support_gate():
    x=np.arange(10.)
    assert simple(x,x,np.zeros(10))["status"]=="insufficient_support"
