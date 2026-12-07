import numpy as np
from analysis.v5.supervisor_paired_chroma_direction import superiority,smooth_score,within,regression,heldout

def test_superiority_and_ties():
    assert superiority([1,2],[1,2])==0
    assert superiority([1,2],[3,4])==50
    assert superiority([3,4],[1,2])==-50
    assert superiority([1],[1])==0
    assert superiority([1,2],[2,3])==37.5
    assert abs(smooth_score([1,2],[3,4],.25)+smooth_score([3,4],[1,2],.25))<1e-10

def test_region_centered_regression_and_holdout():
    g=np.repeat(np.arange(10),8)
    x=np.tile(np.arange(8,dtype=float),10)[:,None]
    y=3*x[:,0]+10*g
    assert abs(within(y,g).mean())<1e-12
    result=regression(x,y,g,["test"])[0]
    assert abs(result["beta"]-3)<1e-9 and result["p_score"]<.01
    assert heldout(x,y,g)["error_ratio"]<.01

def test_unsupported():
    g=np.repeat(np.arange(10),3)
    x=g[:,None]
    assert regression(x,g,g,["test"])[0]["status"]=="insufficient_support"
