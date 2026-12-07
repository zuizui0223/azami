import numpy as np
from analysis.v5.part1_orientation_types import classify,multinomial,taxon_matrices

def test_boundaries():
    y=classify([0,44.999,45,90,134.999,135,180],45,135)
    assert y.argmax(1).tolist()==[0,0,1,1,1,2,2]
    np.testing.assert_array_equal(y.sum(1),1)
def test_multinomial_composition():
    r=np.random.default_rng(3)
    x=r.normal(size=(80,5));ids=np.repeat(np.arange(4),20)
    a=np.column_stack([np.zeros(80),x[:,0]*.5,x[:,0]*1.2]);p=np.exp(a);p/=p.sum(1,keepdims=True)
    b=multinomial(x,p,ids,np.ones(4))
    assert b is not None and b[0,2]>0 and b[0,0]<0
    np.testing.assert_allclose(b.sum(1),0,atol=1e-8)
def test_centering():
    x=np.arange(40).reshape(8,5)/5
    y=np.ones((8,10))
    t=dict(x=x,y=y,n=np.ones(8,int)*5,region=np.repeat([0,1],4))
    a,k,n,p=taxon_matrices([t],regional=True)
    assert k[0] and n[0]==8
    np.testing.assert_allclose(a[0,5:,5:],0)
