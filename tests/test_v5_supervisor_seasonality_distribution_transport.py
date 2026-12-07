import numpy as np
from analysis.v5.supervisor_seasonality_distribution_transport import kernel,transport_weights,cell_features,aggregate,validate

def test_transport_identity_and_direction():
    x=np.r_[np.linspace(10,20,50),np.linspace(60,70,50)]
    label=np.r_[np.zeros(50,int),np.ones(50,int)]
    K=kernel(x,x)
    a,pa=transport_weights(K,label==0,np.ones((100,1)))
    b,pb=transport_weights(K,label==1,np.ones((100,1)))
    assert (pb-pa).T@x>40
    np.testing.assert_allclose((pb-pa).T@np.ones(100),0,atol=1e-10)
    # A constant trait distribution cannot be redistributed by climate weights.
    m,c,d,_=cell_features(np.full(100,25.),np.arange(100),100,np.linspace(10,40,61),2.)
    np.testing.assert_allclose((pb-pa).T@c,0,atol=1e-10)
    np.testing.assert_allclose((pb-pa).T@d,0,atol=1e-10)

def test_fixed_synthetic_shift():
    rng=np.random.default_rng(4)
    g=np.repeat(np.arange(10),30)
    x=rng.uniform(0,100,len(g))
    label=(x>50).astype(int)
    y=20+.2*x+rng.normal(0,.2,len(g))
    grid=np.linspace(15,45,61)
    m,c,d,_=cell_features(y,np.arange(len(x)),len(x),grid,2.)
    rows,_,support=aggregate(x,g,label,m,c,d,grid,30.,25.,35.)
    assert rows[0]["observed"]>7 and rows[0]["predicted"]>5
    assert support["bootstrap_retained"]==499
    assert validate(x,g,c,m,grid)["q2_cdf"]>.5
