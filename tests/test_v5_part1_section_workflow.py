import numpy as np
from analysis.v5.part1_section_workflow import design,pair_factor,group_weights,fit_moments,adequate

def test_section_design():
    lab=np.array(["a"]*3+["b"]*4+["c"]+["unmapped"])
    s,_=design(lab)
    np.testing.assert_allclose([s["section_weighted"][:3].sum(),s["section_weighted"][3:7].sum()],[1,1])
    assert s["section_weighted"][-2:].sum()==0
    assert s["mapped"][-1]==0 and s["all_reference"][-1]==1
def test_pair_invariance():
    node=np.array([[2.,1.,1.]])
    f=np.array([.5,.5,1.])
    a=np.array([0,1]);b=np.array([2,2])
    x=group_weights("section_weighted",f,a,b,False,node)
    np.testing.assert_allclose(x,group_weights("section_weighted",f,b,a,False,node))
def test_moments():
    rng=np.random.default_rng(4);x=rng.normal(size=(100,2));y=x@np.array([.4,-.2])+3
    x=x-x.mean(0);y=y-y.mean()
    raw,v,_,_,_=fit_moments((x.T@x/100)[None],(x.T@y/100).reshape(1,2,1),np.array([[y@y/100]]),np.ones((1,1)))
    np.testing.assert_allclose(raw[0,:,0],[.4,-.2],atol=1e-10)
