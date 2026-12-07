import numpy as np
from analysis.v5.part1_all_community_sensitivity import gram,solve,dissimilarity,mean_gap,endpoint,xyz,s_design

def test_raw_coefficient():
    rng=np.random.default_rng(4);x=rng.normal(size=(200,3));y=x@np.array([.2,.4,-.3])+7
    q=gram(x,y[:,None]);p=solve(q[None],3,1)
    np.testing.assert_allclose(p[0,:,0],[.2,.4,-.3],atol=1e-10)

def test_beta_partition_and_empty():
    a=np.array([[1,1,0],[1,0,0],[0,0,0]],bool)
    b=np.array([[1,0,1],[1,1,1]],bool)
    d,ok=dissimilarity(a,b,np.array([0,1,2]),np.array([0,1,0]))
    np.testing.assert_allclose(d[:2],[[.5,0],[0,.5]])
    assert not ok[2] and np.isnan(d[2]).all()

def test_signed_design_reversal():
    rng=np.random.default_rng(7)
    x=(rng.normal(size=(8,5)),rng.normal(size=(8,5)))
    y=(rng.normal(size=(8,3)),rng.normal(size=(8,3)))
    g=(rng.normal(size=(8,2)),rng.normal(size=(8,2)))
    A=(rng.normal(size=(8,3)),np.ones((8,3),bool),rng.normal(size=(8,5)),rng.random(8),np.ones(8))
    B=(rng.normal(size=(8,3)),np.ones((8,3),bool),rng.normal(size=(8,5)),rng.random(8),np.ones(8))
    u,v=np.indices((8,8)).reshape(2,-1)
    a,p=s_design(x,y,g,A,B,u,v);b,q=s_design(x[::-1],y[::-1],g[::-1],B,A,v,u)
    np.testing.assert_allclose(a,-b)
    for (X,m),(Z,n) in zip(p,q):
        np.testing.assert_array_equal(m,n);np.testing.assert_allclose(X,-Z)
