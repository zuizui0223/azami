import numpy as np
from analysis.v5.supervisor_allcell_water_chroma import scalar,distribution,center_blocks,support_fraction
def test_within_region_and_cdf():
    rng=np.random.default_rng(31)
    g=np.repeat(np.arange(12),30)
    z=rng.normal(size=(len(g),4))
    f=rng.normal(size=len(g))+np.repeat(np.arange(12),30)
    y=2*f+np.repeat(rng.normal(size=12)*50,30)+rng.normal(size=len(g))*.3
    r=scalar(z,f,y,g)
    assert r["status"]=="estimated" and abs(r["beta"]-2)<.1 and r["p_score"]<.05
    yy=np.column_stack([y,y*.5+rng.normal(size=len(g))])
    r,b=distribution(z,f,yy,g)
    assert r["status"]=="estimated" and r["p_score"]<.05 and b.shape==(2,2)
def test_group_support_and_demean():
    x=np.array([[0.,0.],[1.,1.]])
    q=np.array([[.1,.1],[5.,5.]])
    np.testing.assert_array_equal(support_fraction(x,q,np.ones(2),np.arange(2)),[True,False])
    np.testing.assert_allclose(center_blocks(x,np.array([1,1])).mean(0),0.)
    assert scalar(np.ones((30,2)),np.ones(30),np.ones(30),np.repeat(np.arange(10),3))["status"]=="insufficient_support"
