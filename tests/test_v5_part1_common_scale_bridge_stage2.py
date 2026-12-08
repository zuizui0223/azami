import numpy as np
from analysis.v5 import part1_common_scale_bridge as B
from analysis.v5 import part1_common_scale_bridge_stage2 as S

def test_support_excludes_singletons_and_duplicate_coordinates():
    geo=np.array([[35.1,130.1],[35.2,130.1],[35.3,130.1],[35.4,130.1],[35.5,130.1],
                  [36.1,130.1],[37.1,130.1],[37.1,130.1],[37.1,130.1],[37.1,130.1],[37.1,130.1]])
    t=dict(z=np.zeros((len(geo),8)),geo=geo,w=np.full(len(geo),1/len(geo)))
    np.testing.assert_array_equal(S.filter_supported(t),[True]*5+[False]*6)

def test_mean_noise_proxy_and_two_trait():
    z=np.zeros((6,8));z[:,5]=[0,1,2,4,5,6];z[:,6]=[0,2,4,8,10,12];z[:,7]=[1,2,3,1,2,3]
    g=np.array([[35.1,130.1],[35.2,130.1],[35.3,130.1],[36.1,130.1],[36.2,130.1],[36.3,130.1]])
    c=B.cell_moments(z,g,np.full(6,1/6),1)
    np.testing.assert_allclose(S.noise(c),c["var"]/2)
    d=S.endpoints(np.array([[1.,2.,4.]]))
    np.testing.assert_allclose(d,[[7,3,1,2,4]])

def test_corrected_identity_for_all_traits():
    r=np.random.default_rng(7)
    geo=np.column_stack([np.repeat(np.arange(30,40)+.1,6),np.tile(np.linspace(130.1,130.8,6),10)])
    z=r.normal(size=(60,8))
    c=B.cell_moments(z,geo,np.full(60,1/60),1)
    xx,xy,n=S.moments(c,True)
    assert n==45
    np.testing.assert_allclose(xy[:,:5]+xy[:,5:10],xy[:,10:15],atol=1e-10)
    np.testing.assert_allclose(xy[:,15:20]+xy[:,20:25],xy[:,25:30],atol=1e-10)
    np.testing.assert_allclose(xy[:,10:15],xy[:,25:30],atol=1e-10)
    np.testing.assert_allclose(xy[:,1],xy[:,2]+xy[:,3],atol=1e-10)

def test_family_resolution():
    assert 180/(S.BOOT+1)<.05
