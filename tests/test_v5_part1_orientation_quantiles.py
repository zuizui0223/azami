import numpy as np
from itertools import combinations
from analysis.v5.part1_orientation_quantiles import profile,extend,TREND,Q,center_moments,fit_moments,M

def test_exact_rarefaction():
    a=np.array([0,15,24,45,55,80,110,178.])
    exact=np.mean([np.quantile(v,Q) for v in combinations(a,5)],axis=0)
    np.testing.assert_allclose(profile(a,5),exact,atol=1e-10)
    np.testing.assert_allclose(profile(a[:5],5),profile(a[:5]),atol=1e-10)
def test_rank_contrast():
    a=extend(10+40*Q)
    np.testing.assert_allclose(a[-2:], [40,32],atol=1e-12)
    np.testing.assert_allclose(extend(np.ones(19)*90)[-2:],0,atol=1e-12)
def test_uniform_shift():
    rng=np.random.default_rng(4);x=rng.normal(size=(100,5))
    y=extend(60+20*Q[None,:]+x[:,0,None]*3)
    v=fit_moments(center_moments(x,y)[None])[0]
    np.testing.assert_allclose(v[0,:19],3,atol=1e-10)
    np.testing.assert_allclose(v[0,-2:],0,atol=1e-10)
def test_spread():
    rng=np.random.default_rng(4);x=rng.normal(size=(100,5))
    y=extend(60+20*Q[None,:]+x[:,0,None]*10*Q[None,:])
    v=fit_moments(center_moments(x,y)[None])[0]
    np.testing.assert_allclose(v[0,-2:],[10,8],atol=1e-10)
