import numpy as np
from analysis.v5 import part1_grid_free_sections as S
from analysis.v5 import part1_common_scale_bridge as B

def test_hierarchy_and_centering():
    r=np.random.default_rng(7)
    mu=r.normal(size=(9,11))
    v=np.stack([B.cov(r.normal(size=(15,11)),np.full(15,1/15)) for _ in mu])
    lab=np.array(["a"]*4+["b"]*3+["c"]*2)
    w=r.uniform(.1,2,(3,9));w/=w.sum(1,keepdims=True)
    M=S.section_cov(mu,v,lab,w)
    for b in range(len(w)):
        cent=np.stack([w[b,lab==s]@mu[lab==s]/w[b,lab==s].sum() for s in lab])
        d=mu-cent
        np.testing.assert_allclose(M["within_section_mean"][b],d.T@(d*w[b,:,None]),atol=1e-10)
    np.testing.assert_allclose(M["total"],M["within_taxon"]+M["within_section_mean"]+M["among_sections"])

def test_section_equal_weight_and_unknown_not_a_section():
    lab=np.array(["a"]*4+["b"]*3+["c"])
    f=S.factors(lab)
    assert f["mapped_equal_taxon"].sum()==8
    np.testing.assert_allclose([f["mapped_equal_section"][lab==s].sum() for s in ("a","b","c")],1.)
    assert f["supported_equal_section"][-1]==0

def test_balanced_pair_strata():
    labels=np.array(["a|a","a|b","a|b","b|b"])
    F=np.array([[1.],[2.],[4.],[8.]])
    i=np.array([0,0,1,2]);j=np.array([1,2,2,3]);W=np.array([[1.,1.,1.,1.],[2.,1.,2.,1.]])
    z=S.balanced_aggregate(F,W,i,j,labels)
    np.testing.assert_allclose(z[:,0],[(1+3+8)/3,(1+(2*4+4*2)/6+8)/3])
    w=W.copy();w[1,3]=0
    assert np.isnan(S.balanced_aggregate(F,w,i,j,labels)[1]).all()

def test_pair_mean_centering():
    r=np.random.default_rng(8)
    x=r.normal(size=(40,7));y=x[:,2:5].copy()
    F=np.column_stack([(x[:,:,None]*x[:,None,:]).reshape(40,49),
        (x[:,:,None]*y[:,None,:]).reshape(40,21),x,y])
    result=S.pair_fit(F.mean(0,keepdims=True),"between_taxon_means",7,3)
    b=result["axes"][0][0]
    np.testing.assert_allclose(b[:3],np.eye(3),atol=1e-10)
    np.testing.assert_allclose(b[3:],0,atol=1e-10)
