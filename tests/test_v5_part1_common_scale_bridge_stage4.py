import numpy as np
from analysis.v5 import part1_common_scale_bridge as B
from analysis.v5 import part1_common_scale_bridge_stage4 as S

def test_grid_identity():
    r=np.random.default_rng(51)
    geo=np.column_stack([r.uniform(-70,70,300),r.uniform(-175,175,300)])
    y=r.normal(size=(300,3))
    w=r.uniform(.5,1.5,len(y));w/=w.sum()
    for size in (50,100,250,500):
        for ox,oy in ((0,0),(.5,0),(0,.5),(.5,.5)):
            keys=S.grid_codes(geo,"equal_area",size,ox,oy)
            a,b,n,ns,m=S.grid_stats(y,w,keys)
            np.testing.assert_allclose(a+b,B.cov(y,w),atol=1e-10)
            assert 0<=m<=1 and 0<=ns<=n

def test_area_jacobian():
    # Cylindrical equal-area area element = R^2 cos(latitude).
    for lat in (-60.,0.,60.):
        eps=.0001
        q=S.area_xy(np.array([[lat,20.],[lat+eps,20.],[lat,20.+eps]]))
        det=abs(np.linalg.det(np.stack([q[1]-q[0],q[2]-q[0]])))/(np.radians(eps)**2)
        np.testing.assert_allclose(det,S.RADIUS**2*np.cos(np.radians(lat)),rtol=2e-6)

def test_distance_bins():
    a=np.zeros((5,2))
    b=np.array([[0.,0.],[0.,.01],[0.,.2],[0.,2.],[0.,10.]])
    np.testing.assert_array_equal(S.separation(a,b),np.arange(5))

def test_pair_ratios_and_exact_denominator():
    # Replicates at 20 distinct sites; two observations/site.
    # A common normalization remains fixed across all separation bins.
    r=np.random.default_rng(8)
    geo=np.column_stack([np.repeat(np.linspace(10,10.8,20),2),np.zeros(40)])
    y=r.normal(size=(40,3));w=np.full(40,1/40)
    vals,half,count,distinct,locs=S.pair_summary(dict(y=y,geo=geo,w=w),18,draws=200000)
    assert np.isfinite(vals[0]).all() and np.isfinite(vals[1]).all()
    assert np.isnan(vals[-1]).all()
    den=2*S.endpoint_diag(B.cov(y,w))/(1-w@w)
    dd=(y[::2]-y[1::2])**2
    v=np.column_stack([dd.sum(1),dd[:,:2].sum(1),dd]).mean(0)/den
    np.testing.assert_allclose(vals[0],v,rtol=.12)
    assert distinct[0]==20 and locs[0]==20
