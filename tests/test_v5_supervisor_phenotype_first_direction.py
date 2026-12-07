import numpy as np
from analysis.v5.supervisor_phenotype_first_direction import score,vector,compare,analyze

def test_direction_scale_and_sign():
    x=np.column_stack([np.arange(10.),np.zeros((10,4))])
    s=np.arange(10.)
    v,h,l=vector(x,s)
    assert v[0]>0
    np.testing.assert_allclose(vector(x,10+s*3)[0],v)
    assert compare(v,np.array([1.,0,0,0,0]))["angle_deg"]==0.
    assert compare(-v,np.array([1.,0,0,0,0]))["angle_deg"]==180.
    np.testing.assert_allclose(score(np.eye(3),np.ones(3)/3),[-100/3,0,100/3],atol=1e-10)
def test_heldout_direction():
    rng=np.random.default_rng(7)
    g=np.tile(np.arange(12),20)
    lab=np.r_[np.zeros(120,int),np.ones(120,int)]
    x=rng.normal(0,.6,(240,5));x[lab==1,0]+=2
    grid=np.linspace(0,70,121)
    m=20+6*x[:,0]
    P=np.exp(-.5*((grid[None,:]-m[:,None])/4)**2)
    P/=P.sum(1)[:,None]
    full,tab,comp,cv=analyze(P,x,g,lab)
    assert full["cosine"]>.8
    assert cv["within_heldout_corr_phenotype_axis"]>.75
    assert cv["heldout_cells"]==120
