import numpy as np
from rain import periods,fixed,projection
def test():
    p=np.tile(np.arange(1,13),(3,1))
    t=np.zeros_like(p);t[0,[11,0,1]]=6;t[1,2:5]=5
    a=periods(p,t,np.array([1,3,12]))
    assert a['photo'].tolist()==[1,3,12]
    assert a['prior3'].tolist()==[33,15,30]
    assert a['warmest3'].tolist()==[15,12,6]
    assert a['growing5'].tolist()==[15,12,0]
    rng=np.random.default_rng(35)
    taxa=[dict(x=rng.normal(size=(8+i,5))*.1,y=rng.normal(size=(8+i,3)),sector=i%3) for i in range(22)]
    draws=[]
    b,L,_=projection(taxa,draws=draws)
    bb,ll=fixed(taxa,draws)
    np.testing.assert_allclose(b,bb,atol=1e-11)
    np.testing.assert_allclose(np.hstack(L),np.hstack(ll),atol=1e-11)
    print('PASS calendar wrap, thermal threshold, original projection')
if __name__=='__main__':test()
