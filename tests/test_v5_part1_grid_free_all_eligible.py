import numpy as np
from analysis.v5 import part1_grid_free_all_eligible as G
from analysis.v5 import part1_common_scale_bridge as B

def brute(a,b,within):
    d=(a[:,None,:]-b[None,:,:])**2
    if within:d=d[~np.eye(len(a),dtype=bool)]
    else:d=d.reshape(-1,a.shape[1])
    return d.mean(0),d.T@d/len(d)

def test_exact_fourth_moments():
    r=np.random.default_rng(17)
    a=r.normal(size=(13,11));b=r.normal(size=(7,11))
    for u,v,within in ((a,b,False),(a,a,True)):
        q,Q=G.pair_raw(G.moment(u),G.moment(v),within)
        e,E=brute(u,v,within)
        np.testing.assert_allclose(q,e,atol=1e-10)
        np.testing.assert_allclose(Q,E,atol=1e-10)

def test_singletons_and_expected_pair_decomposition():
    r=np.random.default_rng(18)
    data=[]
    for n in (1,2,15,8):
        geo=r.uniform(-10,10,(n,2));z=r.normal(size=(n,8))
        data.append(dict(n=n,z=z,geo=geo,v=np.column_stack([z,B.xyz(geo)])))
    assert G.pair_raw(G.moment(data[0]["v"]),G.moment(data[0]["v"]),True) is None
    D,spread=G.pair_dataset(data,G.TRAITS)
    assert len(D["within_taxon"]["i"])==3
    assert len(D["between_taxon_means"]["i"])==6
    assert D["between_taxon_means"]["taxa"]==4
    np.testing.assert_allclose(D["cross_taxon_pair_centered"]["y"],D["between_taxon_means"]["y"]+spread)
    np.testing.assert_allclose(D["cross_taxon_pair_centered"]["x"][:,1],D["between_taxon_means"]["x"][:,1])

def test_chord_and_coordinate_invariance():
    geo=np.array([[0.,179.],[0.,-179.],[90.,0.]])
    xyz=B.xyz(geo)
    np.testing.assert_allclose(np.sum((xyz[0]-xyz[1])**2),2*(1-np.cos(np.radians(2))),atol=1e-12)
    np.testing.assert_allclose(np.sum((xyz[0]-xyz[2])**2),2.,atol=1e-12)
    r=np.random.default_rng(2);v=r.normal(size=(11,8))
    Q,_=np.linalg.qr(r.normal(size=(3,3)))
    a=np.column_stack([v,xyz[np.arange(len(v))%3]])
    b=a.copy();b[:,-3:]=a[:,-3:]@Q
    x,y=G.maps(G.TRAITS)
    mu,M=G.pair_raw(G.moment(a),G.moment(a),True)
    nu,N=G.pair_raw(G.moment(b),G.moment(b),True)
    np.testing.assert_allclose(mu@x,nu@x,atol=1e-10)
    np.testing.assert_allclose(x.T@M@y,x.T@N@y,atol=1e-10)

def test_bootstrap_node_multiplicity():
    W=np.array([[1.,1.,1.],[2.,1.,0.]])
    i=np.array([0,0,1]);j=np.array([1,2,2]);x=np.array([[1.,2.],[3.,4.],[5.,6.]])
    np.testing.assert_allclose(G.agg_group(x,W,i,j,np.ones(3)),[[3,4],[1,2]])
    np.testing.assert_allclose(G.agg_group(x,W,i,j,np.array([1.,2.,3.]))[0],np.average(x,axis=0,weights=[1.,2.,3.]))

def test_distance_slope_identity():
    r=np.random.default_rng(32);data=[]
    for n in (3,15,18):
        x=r.normal(size=(n,5));y=x[:,:3];g=r.uniform(-20,20,(n,2))
        z=np.column_stack([x,y])
        data.append(dict(n=n,z=z,geo=g,v=np.column_stack([z,B.xyz(g)])))
    D,_=G.pair_dataset(data,G.TRAITS)
    for name in ("within_taxon","cross_taxon_pair_centered"):
        q=D[name]
        # Exactly Y_joint3 = 5*climate_squared_rms minus remaining two axis squares.
        A=q["A"].mean(0);C=q["C"].mean(0)
        b=G.fit(A[None,1:,1:],C[None,1:,:])[0]
        np.testing.assert_allclose(b[:,0],[0,1,1,1,0,0],atol=1e-8)
