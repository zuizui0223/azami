"""Checks against exhaustive Euclidean search, including exact and near ties."""
from .accelerated import knn_scaled, train_knn
import numpy as np


def compare(x,z,y,k):
    predicted, distances = knn_scaled(x,z,y,k)
    for i,r in enumerate(z):
        d = np.sqrt(((x-r)**2).sum(axis=1))
        included = d <= np.partition(d,k-1)[k-1] + 1.e-10
        assert included.sum() >= k
        np.testing.assert_allclose(predicted[i],y[included].mean(0),rtol=0,atol=1.e-10)
        np.testing.assert_allclose(distances[i],d.min(),rtol=0,atol=1.e-12)


def test_ties():
    rng=np.random.default_rng(10421)
    # 511 nearer observations, many observations across the 512th rank.
    x=np.zeros((4096,5))
    x[:511,0]=rng.random(511)*.95
    x[511:,0]=rng.choice([1.,-1.],size=len(x)-511)
    x[1024:2048,0]*=1.+.9e-10
    x[2048:,0]*=1.+1.1e-10
    y=rng.normal(size=(len(x),3))
    z=np.zeros((3,5))
    z[1,0]=1.
    z[2,0]=-1.
    compare(x,z,y,512)
    compare(np.zeros_like(x),z,y,512)


def test_random():
    rng=np.random.default_rng(14352)
    for n,k in [(15,15),(90,15),(512,512),(6000,512),(11012,512)]:
        x=rng.normal(size=(n,5))
        z=rng.normal(size=(31,5))
        y=rng.normal(size=(n,3))
        compare(x,z,y,k)
        ids=rng.integers(n,size=n)
        compare(x[ids].round(1),z,y[ids],k)
        x[:,0]=9.
        sd=x.std(0)
        sd[sd<1.e-10]=1.
        def standard(a):return (a-x.mean(0))/sd
        actual=train_knn(x,z,y)
        ref=knn_scaled(standard(x),standard(z),y,min(n,512,max(15,int(np.ceil(.1*n)))))[0]
        np.testing.assert_allclose(actual,ref,atol=1.e-12)


if __name__=='__main__':
    test_ties()
    test_random()
    print('PASS: exhaustive distance, means, duplicates, 512th ties, tolerance, small n, constant columns')
