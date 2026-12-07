import numpy as np
from analysis.v5.supervisor_dry_season import precipitation_metrics,block_interval

def test_annual_and_cyclic_dry_quarter():
    a=np.full((3,12),50.)
    a[0,[11,0,1]]=[1.,2.,3.]
    a[1]=10.
    a[2,4]=np.nan
    out=precipitation_metrics(a)
    np.testing.assert_allclose(out[0],[456,1,6])
    np.testing.assert_allclose(out[1],[120,10,30])
    assert np.isnan(out[2]).all()

def test_invalid_months_are_not_imputed():
    a=np.ones((2,12))
    a[0,3]=-1.
    a[1,4]=np.inf
    assert np.isnan(precipitation_metrics(a)).all()

def test_block_interval_resamples_regions():
    delta=np.repeat(3.,16)
    blocks=np.repeat(np.arange(8),2)
    np.testing.assert_allclose(block_interval(delta,blocks),[3.,3.])
    assert np.isnan(block_interval(delta,np.zeros(16))).all()
