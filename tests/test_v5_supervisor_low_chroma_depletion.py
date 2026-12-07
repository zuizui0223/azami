import numpy as np
from analysis.v5.supervisor_low_chroma_depletion import region_decomposition,partition_hist

def test_region_decomposition():
    y=np.array([10.,10.,10.,-20.])
    g=np.array([0,0,0,1])
    r=region_decomposition(y,g)
    assert r["mean"]==2.5
    assert r["equal_region_mean"]==-5
    assert r["positive_regions"]==1 and r["negative_regions"]==1
    assert r["loo_min"]==-20 and r["loo_max"]==10
    assert abs(r["max_region_abs_contribution"]-.6)<1e-12
    assert abs(r["cancellation"]-.8)<1e-12

def test_partition():
    h=np.ones((2,125))/125
    p=partition_hist(h,1,125)
    np.testing.assert_allclose(p,[[.2,.6,.2],[.2,.6,.2]])
