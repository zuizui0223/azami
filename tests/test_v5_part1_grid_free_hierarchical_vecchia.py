import numpy as np
from scipy.spatial.distance import cdist
from analysis.v5 import part1_grid_free_hierarchical_vecchia as M
from analysis.v5 import part1_common_scale_bridge as B

def test_nearest_predecessors_exact_distances():
    rng=np.random.default_rng(18)
    points=rng.normal(size=(67,3));points[13]=points[2]
    nn=M.predecessors(points,7)
    d=cdist(points,points)
    for i,r in enumerate(nn):
        r=r[r>=0]
        assert np.all(r<i) and len(np.unique(r))==len(r)
        np.testing.assert_allclose(np.sort(d[i,r]),np.sort(d[i,:i])[:7],atol=1e-12)

def test_vecchia_full_predecessors_matches_dense():
    r=np.random.default_rng(7);z=r.normal(size=(23,6));geo=r.uniform(-15,15,(23,2))
    geo[7]=geo[2]
    t=M.prepare([dict(z=z,geo=geo)],np.array(["unmapped"]),19,m=23)[0]
    order=np.random.default_rng(19).permutation(len(z));pts=B.xyz(geo)[order]
    C=np.eye(len(z))+.8*M.matern(cdist(pts,pts)*M.EARTH,450.)
    A=t["A"]
    g,l=M.vecchia_gram(t,.8,450.)
    np.testing.assert_allclose(g,A.T@np.linalg.solve(C,A),atol=1e-9)
    np.testing.assert_allclose(l,np.linalg.slogdet(C)[1],atol=1e-9)

def test_nested_random_effect_marginalization():
    rng=np.random.default_rng(24)
    lab=np.array(["a","a","b","b","unmapped","unmapped","unmapped","unmapped"])
    taxa=[]
    for s in lab:
        n=15;z=rng.normal(size=(n,6));z[:,:5]+=rng.normal(size=5)
        taxa.append(dict(z=z,geo=rng.uniform(-20,20,(n,2))))
    T=M.prepare(taxa,lab,42,m=20);ratio=.65;scale=600.
    vs=np.array([.4,.12,.5,.09])
    grams=[M.vecchia_gram(t,ratio,scale) for t in T]
    blocks,ld=M.mixed_grams(T,grams,vs)
    A=np.concatenate([t["A"] for t in T]);n=len(A)
    K=np.eye(n);starts=np.r_[0,np.cumsum([t["n"] for t in T])]
    for i,t in enumerate(T):
        ix=slice(starts[i],starts[i+1]);order=np.random.default_rng(42+i).permutation(t["n"])
        pts=B.xyz(taxa[i]["geo"])[order];q=t["A"][:,M.Q]
        K[ix,ix]+=ratio*M.matern(cdist(pts,pts)*M.EARTH,scale)
        K[ix,ix]+=(q*np.r_[vs[0],np.full(5,vs[1])])@q.T
    for label in ("a","b"):
        ids=np.concatenate([np.arange(starts[i],starts[i+1]) for i in np.flatnonzero(lab==label)])
        q=A[ids][:,M.Q]
        K[np.ix_(ids,ids)]+=(q*np.r_[vs[2],np.full(5,vs[3])])@q.T
    truth=A.T@np.linalg.solve(K,A)
    np.testing.assert_allclose(blocks.sum(0),truth,atol=1e-8)
    np.testing.assert_allclose(ld,np.linalg.slogdet(K)[1],atol=1e-8)
    fit=M.reml_details(blocks,ld,n)
    np.testing.assert_allclose(fit["beta"],np.linalg.solve(truth[:M.P,:M.P],truth[:M.P,M.P]),atol=1e-8)
    assert fit["clusters"]==6 and np.isfinite(fit["objective"])

def test_singleton_retains_mean_predictors_and_random_intercept():
    z=np.arange(6.)[None,:]
    t=M.prepare([dict(z=z,geo=np.array([[30.,130.]]))],["unmapped"],42)[0]
    np.testing.assert_allclose(t["A"][0,6:11],0)
    np.testing.assert_allclose(t["A"][0,1:6],z[0,:5])
    g,l=M.vecchia_gram(t,.4,100.)
    np.testing.assert_allclose(g,t["gram"]/1.4)
    np.testing.assert_allclose(l,np.log(1.4))
