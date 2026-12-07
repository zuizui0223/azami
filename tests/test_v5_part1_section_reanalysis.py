import numpy as np
from analysis.v5.part1_section_reanalysis import balanced,group_support,node_weights
def test_balance():
    labels=np.array(["a","a","a","b","b"])
    W=np.array([[1,1,1,1,1],[1,2,0,0,0]])
    q,ok,n=balanced(W,labels,np.ones(5,bool))
    assert n==2 and ok.tolist()==[True,False]
    np.testing.assert_allclose([q[0,:3].sum(),q[0,3:].sum()],[1,1])
def test_group_support():
    lab=np.array(["a"]*3+["b"]*3+["unmapped"])
    a,b=np.meshgrid(np.arange(3),np.arange(3,7));a=a.ravel();b=b.ravel()
    mask=lab[b]!="unmapped"
    g,ok=group_support(lab,a,b,False,mask)
    assert ok.sum()==9 and len(set(g[ok]))==1
def test_bootstrap_fixed_strata():
    lab=np.array(["a"]*3+["b"]*2+["unmapped"])
    w=node_weights(lab,20,20261207)
    assert np.all(w[:,:3].sum(1)==3) and np.all(w[:,3:5].sum(1)==2)
