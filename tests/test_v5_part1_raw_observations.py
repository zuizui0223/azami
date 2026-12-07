import numpy as np
from scipy.special import ndtr
from analysis.v5.part1_raw_observations import local_weights,centered_moment,regress,match_contrasts,qder,GRID,permutation_metrics
from analysis.v5.part1_bidirectional_distance import analogue_contrast

def test_weights():
    np.testing.assert_allclose(local_weights([[0,0],[0,0],[0,5]],100),[.5,.5,1])
def test_moments():
    r=np.random.default_rng(7);x=r.normal(size=(3,30,2));y=x@np.array([[1.,2.,3.,4.],[.1,.2,.3,.4]])
    S=centered_moment(x,y);b,_,_=regress(S,2,standardize=False)
    np.testing.assert_allclose(b,np.broadcast_to([[1.,2.,3.,4.],[.1,.2,.3,.4]],b.shape),atol=1e-10)
def test_matches():
    c=np.array([[.1,.2,1.,1.2]])
    g=np.array([[1.,2.,1.01,2.1]])
    y=np.arange(16.).reshape(1,4,4)
    a,ok=match_contrasts(c,g,y)
    r=analogue_contrast(np.column_stack([c[0],g[0]]),y[0])
    assert ok[0,0]
    np.testing.assert_allclose(a[0,0],r[0])
def test_shift():
    z=(GRID-75)/20
    F=ndtr(z)[None,:];D=np.exp(-z*z/2)[None,:]/(20*np.sqrt(2*np.pi))
    b,_=qder(F,D,-3*D)
    np.testing.assert_allclose(b,3,atol=1e-10)
def test_components():
    r=np.random.default_rng(6);m=permutation_metrics(r.normal(size=(4,8,8,3)))
    np.testing.assert_allclose(m[...,1:4].sum(-1),m[...,0])
