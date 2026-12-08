import numpy as np
from analysis.v5 import part1_all_eligible as A
from analysis.v5 import part1_common_scale_bridge as B

def test_all_pairs_match_brute_force():
    g=np.array([0.,.1,.3,.4,.5,.6])
    y=np.arange(30.).reshape(6,5)
    near=np.array([True,False,True,False,False,True])
    match=A.nearest_match(g,y,near,tol=.25)
    a,b=g[near],g[~near]
    delta=abs(a[:,None]-b[None,:])
    keep=delta.min(1)<=.25
    tied=np.isclose(delta,delta.min(1)[:,None],atol=1e-12,rtol=0)
    target=(tied@y[~near])/tied.sum(1)[:,None]
    np.testing.assert_allclose(match[0],(y[near][keep]-target[keep]).mean(0),atol=1e-10)
    assert match[1]==keep.sum()

def test_singleton_no_fictitious_within_pair():
    t=dict(x=np.zeros((1,5)),y=np.zeros((1,3)),geo=np.zeros((1,2)))
    assert A.group(t,t,True) is None
    q=B.cell_moments(np.arange(8.)[None,:],np.array([[35.,130.]]),np.ones(1),1)
    np.testing.assert_allclose(q["local"],0)
    np.testing.assert_allclose(q["regional"],0)

def test_exact_group_moments():
    r=np.random.default_rng(7)
    t=dict(x=r.normal(size=(12,5)),y=r.normal(size=(12,3)),geo=r.uniform(-20,20,(12,2)))
    q=A.group(t,t,True)
    i,j=np.triu_indices(12,1)
    dx=abs(t["x"][i]-t["x"][j]);dy=abs(t["y"][i]-t["y"][j])
    c=np.linalg.norm(dx,axis=1)/np.sqrt(5);g=np.log1p(B.great_circle(t["geo"][i],t["geo"][j])/100)
    X=np.column_stack([c,g,c>A.THRESH,g*g,dx])
    Y=np.column_stack([np.linalg.norm(dy,axis=1),np.linalg.norm(dy[:,:2],axis=1),dy])
    X-=X.mean(0);Y-=Y.mean(0)
    assert q["pairs"]==66
    np.testing.assert_allclose(q["xx"],X.T@X/66,atol=1e-10)
    np.testing.assert_allclose(q["xy"],X.T@Y/66,atol=1e-10)

def test_taxon_node_weights_and_empty_support():
    W=np.array([[1.,1.,1.],[2.,1.,0.]])
    i=np.array([0,0,1]);j=np.array([1,2,2]);M=np.array([[1.,2.],[3.,4.],[5.,6.]])
    q=A.weighted_groups(M,W,i,j,False,np.ones(3,bool))
    np.testing.assert_allclose(q,[[3,4],[1,2]])
    q=A.weighted_groups(M,W,i,j,False,np.zeros(3,bool))
    assert q.shape==(2,2) and np.isnan(q).all()

def test_cartesian_signed_identity():
    r=np.random.default_rng(8);a=r.normal(size=(5,8));b=r.normal(size=(11,8))
    d=(a[:,None,:]-b[None,:,:]).reshape(-1,8)
    target=B.cov(a,np.ones(len(a))/len(a))+B.cov(b,np.ones(len(b))/len(b))
    np.testing.assert_allclose(B.cov(d,np.ones(len(d))/len(d)),target,atol=1e-10)
