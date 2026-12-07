import numpy as np
from analysis.v5.part1_common_scale_bridge import (
    BOOT, cell_moments, cov, codes, pair_moments, slopes, covariance_stage, distance_stage
)

def test_nested_common_weight():
    r=np.random.default_rng(8)
    z=r.normal(size=(300,8))
    geo=np.column_stack([r.uniform(35,44,300),r.uniform(130,139,300)])
    w=r.uniform(.1,1,300);w/=w.sum()
    a=cell_moments(z,geo,w,1);b=cell_moments(z,geo,w,5)
    np.testing.assert_array_equal(codes(geo,1)//5,codes(geo,5))
    np.testing.assert_allclose(a["local"]+a["regional"],cov(z,w),atol=1e-11)
    np.testing.assert_allclose(b["local"]+b["regional"],cov(z,w),atol=1e-11)
    assert np.linalg.eigvalsh(b["local"]-a["local"]).min()>-1e-9

def test_squared_distance_identity_bruteforce():
    r=np.random.default_rng(19);z=r.normal(size=(6,8))
    geo=np.array([[35.1,130.1],[35.2,130.2],[35.4,130.4],[36.1,130.1],[36.2,130.2],[36.4,130.4]])
    w=np.array([1.,2,3,4,5,6]);w/=w.sum()
    a=cell_moments(z,geo,w,1)
    pa=w[:3]/w[:3].sum();pb=w[3:]/w[3:].sum()
    exact=np.einsum("i,j,ijk->k",pa,pb,(z[:3,None,5:]-z[None,3:,5:])**2)
    np.testing.assert_allclose(exact,(a["mu"][0,5:]-a["mu"][1,5:])**2+a["var"].sum(0),atol=1e-11)

def test_distance_group_moments():
    r=np.random.default_rng(31);g=np.column_stack([r.uniform(20,60,80),r.uniform(-100,-50,80)])
    z=r.normal(size=(80,8));w=np.full(80,1/80)
    a=cell_moments(z,g,w,5)
    xx,xy,n=pair_moments(a,a,True)
    assert n==len(a["mass"])*(len(a["mass"])-1)//2
    np.testing.assert_allclose(xy[:,:4]+xy[:,4:8],xy[:,8:],atol=1e-11)
    b=slopes(xx[None],xy[None])
    np.testing.assert_allclose(b[:,:,:4]+b[:,:,4:8],b[:,:,8:],atol=1e-11)
    xx,xy,n=pair_moments(a,a,False)
    assert n==len(a["mass"])**2

def test_scale_contrast_not_significance_comparison():
    r=np.random.default_rng(51);taxa=[]
    # True photo-level local slope 0.5, regional mean slope 2.0, each
    # local residual climate has exactly zero regional mean.
    for j in range(12):
        x=r.normal(size=(10,5));u=r.normal(size=(10,8,5));u-=u.mean(1,keepdims=True)
        X=(x[:,None,:]+u).reshape(-1,5)
        Y=np.repeat(2*x[:,:3],8,axis=0)+.5*u[:,:,:3].reshape(-1,3)
        # Distinct 1-degree cells with paired photos; some share 5-degree cells.
        geo=np.column_stack([np.repeat(30+2*np.arange(10)+.1,8),np.full(80,130.1)])
        taxa.append(dict(z=np.column_stack([X,Y]),geo=geo,w=np.full(80,1/80)))
    W=np.full((BOOT+1,len(taxa)),1/len(taxa))
    A,R,C,by=covariance_stage(taxa,np.zeros(8),np.ones(8),W,"density100")
    def est(level):
        return next(x["estimate"] for x in R if x["grain"]==1 and x["level"]==level and x["trait"]=="angle" and x["axis"]=="annual_rain")
    np.testing.assert_allclose([est("local"),est("regional"),est("regional_minus_local")],[.5,2,1.5],atol=1e-10)
    D=distance_stage(by,W)
    assert len(D)==96
    assert all(np.isfinite(q["estimate"]) for q in D)
