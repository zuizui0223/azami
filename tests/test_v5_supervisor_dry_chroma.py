import numpy as np
from analysis.v5.supervisor_dry_chroma import estimate
def test_known_slope():
    rng=np.random.default_rng(42)
    g=np.repeat(np.arange(12),10)
    z=rng.normal(size=(len(g),6))
    x=np.column_stack([np.ones(len(g)),z])
    y=2*z[:,-1]+rng.normal(scale=.5,size=len(g))
    r=estimate(x,y,g)
    assert r["status"]=="estimated" and abs(r["beta"]-2)<.2 and r["p_score"]<.05
def test_small_and_rank_deficient():
    x=np.ones((30,7));y=np.arange(30.)
    assert estimate(x,y,np.repeat(np.arange(10),3))["status"]=="insufficient_support"
