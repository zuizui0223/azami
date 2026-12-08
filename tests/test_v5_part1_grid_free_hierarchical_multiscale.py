import numpy as np
from scipy.spatial.distance import cdist
from analysis.v5 import part1_grid_free_hierarchical_multiscale as M
from analysis.v5 import part1_grid_free_hierarchical_vecchia as H
from analysis.v5 import part1_common_scale_bridge as B

def test_exact_gaussian_smooth_and_reconstruction():
    r=np.random.default_rng(12);z=r.normal(size=(33,6));geo=r.uniform(-20,20,(33,2))
    geo[4]=geo[2]
    w=z[:,:5]-z[:,:5].mean(0)
    d=cdist(B.xyz(geo)*H.EARTH,B.xyz(geo)*H.EARTH,"sqeuclidean")
    smooth=M.smooth_climate(z,geo,chunk=8)
    for j,h in enumerate(M.BANDS):
        K=np.exp(-d/(2*h*h));s=(K@w)/K.sum(1)[:,None];s-=s.mean(0)
        np.testing.assert_allclose(smooth[:,j],s,atol=1e-12)
        np.testing.assert_allclose(z[:,:5].mean(0)+s+(w-s),z[:,:5],atol=1e-12)
    np.testing.assert_allclose(M.smooth_climate(z[:1],geo[:1]),0,atol=1e-12)

def test_projection_preserves_original_random_slope_design():
    r=np.random.default_rng(13);full=r.normal(size=(30,28));full[:,0]=1
    for h in (None,*M.BANDS):
        T,J=M.projection(h)
        x=full@T
        np.testing.assert_allclose(x@J,full[:,[0,6,7,8,9,10]],atol=1e-12)
        if h is not None:
            np.testing.assert_allclose(x[:,6:11]+x[:,11:16],full[:,6:11],atol=1e-12)

def fixture():
    r=np.random.default_rng(19);lab=np.array(["a","a","b","b","unmapped","unmapped","unmapped","unmapped","unmapped","unmapped"])
    taxa=[]
    for s in lab:
        n=21;z=r.normal(size=(n,6));z[:,:5]+=r.normal(size=5)
        geo=r.uniform(-22,22,(n,2))
        taxa.append(dict(z=z,geo=geo,n=n))
    return taxa,lab

def test_baseline_whitening_and_nested_reml_equal_old():
    taxa,lab=fixture();seed=42
    smooth=[M.smooth_climate(t["z"],t["geo"],chunk=10) for t in taxa]
    old=H.prepare(taxa,lab,seed,21);new=M.make_geometry(taxa,lab,smooth,seed,21)
    theta=np.log([.4,.12,.5,.09,.65,600.])
    grams=[M.whiten(t,.65,600.) for t in new]
    for t,(A,ld) in zip(old,grams):
        v,l=H.vecchia_gram(t,.65,600.)
        np.testing.assert_allclose(A[:13,:13],v,atol=1e-9)
        np.testing.assert_allclose(ld,l,atol=1e-9)
    old_b,old_l=H.mixed_grams(old,[H.vecchia_gram(t,.65,600.) for t in old],np.exp(theta[:4]))
    b,l=M.block_grams(new,grams,theta,None)
    np.testing.assert_allclose(b,old_b,atol=1e-8);np.testing.assert_allclose(l,old_l,atol=1e-8)
    n=sum(t["n"] for t in taxa)
    a=H.reml_details(old_b,old_l,n);q=M.reml_details(b,l,n,True)
    np.testing.assert_allclose(q["beta"],a["beta"],atol=1e-9)
    np.testing.assert_allclose(q["objective"],a["objective"],atol=1e-8)
    np.testing.assert_allclose(q["score_cov"],a["cov_cluster"],atol=1e-9)
    assert q["valid_delete_blocks"]==q["clusters"]

def test_multiscale_dense_covariance_and_delete_block():
    taxa,lab=fixture();seed=81
    smooth=[M.smooth_climate(t["z"],t["geo"]) for t in taxa]
    new=M.make_geometry(taxa,lab,smooth,seed,21)
    theta=np.log([.35,.07,.2,.08,.22,400.])
    T,J=M.projection(1000)
    X=np.concatenate([t["A"]@T for t in new]);n=len(X);p=X.shape[1]-1
    starts=np.r_[0,np.cumsum([t["n"] for t in new])]
    V=np.eye(n);v=np.exp(theta[:4])
    for i,t in enumerate(new):
        ix=slice(starts[i],starts[i+1]);order=np.random.default_rng(seed+i).permutation(t["n"])
        pts=B.xyz(taxa[i]["geo"])[order]*H.EARTH;Z=X[ix]@J
        V[ix,ix]+=.22*H.matern(cdist(pts,pts),400.)
        V[ix,ix]+=(Z*np.r_[v[0],np.full(5,v[1])])@Z.T
    for s in ("a","b"):
        ids=np.concatenate([np.arange(starts[i],starts[i+1]) for i in np.flatnonzero(lab==s)])
        Z=X[ids]@J;V[np.ix_(ids,ids)]+=(Z*np.r_[v[2],np.full(5,v[3])])@Z.T
    b,l=M.block_grams(new,[M.whiten(t,.22,400.) for t in new],theta,1000)
    truth=X.T@np.linalg.solve(V,X)
    np.testing.assert_allclose(b.sum(0),truth,atol=1e-8)
    np.testing.assert_allclose(l,np.linalg.slogdet(V)[1],atol=1e-8)
    det=M.reml_details(b,l,n,True)
    np.testing.assert_allclose(det["beta"],np.linalg.solve(truth[:p,:p],truth[:p,p]),atol=1e-8)
    # First modeled block is the first known section (two taxa).
    xx=X[starts[2]:];vv=V[starts[2]:,starts[2]:]
    a=xx.T@np.linalg.solve(vv,xx)
    np.testing.assert_allclose(det["loo"][0],np.linalg.solve(a[:p,:p],a[:p,p]),atol=1e-8)
    assert det["valid_delete_blocks"]==det["clusters"]
