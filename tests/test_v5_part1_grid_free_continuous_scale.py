import numpy as np
from analysis.v5 import part1_grid_free_continuous_scale as S
from analysis.v5 import part1_common_scale_bridge as B

def test_exact_kernel_moments_and_complement():
    r=np.random.default_rng(41)
    z=r.normal(size=(18,8));geo=r.uniform(-2.,2.,(18,2))
    t=dict(z=z,geo=geo,n=len(z))
    q=S.integrate(t,17)
    assert q["method"]=="exact"
    assert q["pair_evaluations"]==18*17
    i,j=np.where(~np.eye(len(z),dtype=bool))
    d=z[i]-z[j];p=B.xyz(geo)
    u=np.sum((p[i]-p[j])**2,axis=1)*S.RADIUS**2/(2*100.**2)
    K=np.exp(-u)
    expected=K@S.features(d)/len(i)
    idx=list(S.BANDWIDTH).index(100.)
    np.testing.assert_allclose(q["half"][0,1+idx],expected,atol=1e-10)
    np.testing.assert_allclose(q["half"][0,1+idx]+q["half"][0,1+len(S.BANDWIDTH)+idx],q["exact"],atol=1e-10)
    np.testing.assert_allclose(q["half"][0],q["half"][1])

def test_every_anchor_and_no_self_with_duplicate_coordinates():
    p=np.zeros((300,3));p[:,0]=1
    p[-3:]=np.eye(3)
    nn=S.neighbours(p,S.KNN)
    assert not np.any(nn==np.arange(len(p))[:,None])
    assert all(len(np.unique(row))==S.KNN for row in nn)
    count=np.zeros(len(p),int)
    for a,b,w in S.pair_batches(len(p),nn,np.random.default_rng(42)):
        assert np.all(a!=b) and np.all(w>0)
        count+=np.bincount(a,minlength=len(p))
    assert np.all(count==S.HALF_UNIFORM+S.HALF_NEAR)

def test_proposal_mixture_is_exactly_correctable():
    n=40;k=8
    for i in (0,12,39):
        ids=np.delete(np.arange(n),i);near=ids[:k]
        q=.5/(n-1)+.5/k*np.isin(ids,near)
        r=(1/(n-1))/q
        np.testing.assert_allclose(q.sum(),1.)
        np.testing.assert_allclose(q*r,np.full(n-1,1/(n-1)))

def test_importance_integration_has_known_reference():
    r=np.random.default_rng(7)
    z=r.normal(size=(400,6));geo=r.uniform(-3.,3.,(400,2))
    q=S.integrate(dict(z=z,geo=geo,n=len(z)),19)
    assert q["method"]=="importance"
    assert q["pair_evaluations"]==400*2*(S.HALF_UNIFORM+S.HALF_NEAR)
    est=q["half"][:,0].mean(0);exact=q["exact"]
    assert np.linalg.norm(est-exact)/np.linalg.norm(exact)<.12
    assert S.integrate(dict(z=z[:1],geo=geo[:1],n=1),19) is None
