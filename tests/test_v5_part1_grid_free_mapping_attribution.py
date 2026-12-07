import numpy as np
from analysis.v5 import part1_grid_free_mapping_attribution as M

def test_residualized_contributions_reconstruct_global_slope():
    rng=np.random.default_rng(27)
    As=[];Cs=[]
    for n in [3,8,17,25,40]:
        x=rng.normal(size=(n,5))
        x[:,1]+=.7*x[:,0]
        y=x@rng.normal(size=(5,3))+rng.normal(size=(n,3))
        As.append(x.T@x/n)
        Cs.append(x.T@y/n)
    A=np.stack(As);C=np.stack(Cs)
    truth=np.linalg.solve(A.sum(0),C.sum(0))
    for axis in range(5):
        den,num=M.residual_contribution(A,C,axis)
        np.testing.assert_allclose(den.sum(),1)
        assert np.all(den>=0)
        np.testing.assert_allclose(num.sum(0),truth[axis])
        np.testing.assert_allclose(num[:2].sum(0)+num[2:].sum(0),truth[axis])

def test_identical_response_slope_is_additive():
    rng=np.random.default_rng(8)
    X=rng.normal(size=(6,11,5));A=np.einsum("nki,nkj->nij",X,X)
    beta=rng.normal(size=(5,2));C=A@beta
    for axis in range(5):
        den,num=M.residual_contribution(A,C,axis)
        np.testing.assert_allclose(num,den[:,None]*beta[axis],atol=1e-10)
