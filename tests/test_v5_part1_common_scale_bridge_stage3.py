import numpy as np
from scipy.optimize._numdiff import approx_derivative
from analysis.v5 import part1_common_scale_bridge_stage3 as S

def synthetic():
    r=np.random.default_rng(31)
    local=np.array([.2,-.1,.15,.05,-.25])
    scale=np.array([.18,-.12,.07,.10,-.08])
    regional=np.array([.3,.2,-.15,.12,.08])
    summaries=[]
    for j in range(5):
        n=45
        mass=r.uniform(.5,1.5,n);mass/=mass.sum()
        x=r.normal(size=(n,5));x-=mass@x
        xx=np.tile(np.eye(5),(n,1,1))*.3
        xy=np.repeat((xx@local)[:,:,None],3,axis=2)
        yy=np.repeat(((np.exp(-.2+x@scale))+.3*(local@local))[:,None],3,axis=1)
        y=np.repeat((x@regional)[:,None],3,axis=1)
        summaries.append(dict(mass=mass,x=x,xx=xx,xy=xy,yy=yy,y=y,h=np.full(n,.1)))
    return summaries,local,scale,regional

def test_gradient():
    s,*_=synthetic()
    d=S.pack(s,0,True)
    z=np.random.default_rng(9).normal(scale=.15,size=55)
    _,g=S.objective(z,d,.1)
    numerical=approx_derivative(lambda t:S.objective(t,d,.1)[0],z,method="3-point").ravel()
    np.testing.assert_allclose(g,numerical,atol=2e-7,rtol=1e-5)

def test_recovery_and_penalty():
    s,l,v,r=synthetic()
    reg,individual=S.regional(s,.1)
    np.testing.assert_allclose(reg[:,0],r,atol=1e-9)
    f,d=S.local_fit(s,0,.1,False)
    assert d["ok"],d
    np.testing.assert_allclose(f[:,:5],np.tile(l,(5,1)),atol=2e-4)
    np.testing.assert_allclose(f[:,6:],np.tile(v,(5,1)),atol=2e-4)
    np.testing.assert_allclose(f[:,5],-.2,atol=2e-4)

def test_cell_summary_centering():
    rng=np.random.default_rng(12)
    z=rng.normal(size=(40,8));w=np.full(40,1/40)
    geo=np.column_stack([np.repeat(np.arange(30,38)+.1,5),np.tile(np.linspace(130.1,130.7,5),8)])
    q=S.summaries([dict(z=z,geo=geo,w=w)],np.zeros(8),np.ones(8),1)[0]
    np.testing.assert_allclose(q["mass"]@q["x"],np.zeros(5),atol=1e-12)
    np.testing.assert_allclose(q["h"],.2)
    np.testing.assert_allclose(q["xx"][0],np.cov(z[:5,:5],rowvar=False,ddof=0),atol=1e-12)

def test_variance_ratio_not_sd():
    f=np.ones((3,4,5))*.2
    rows=S.results(f,np.empty((0,)),5,"point",1,.1,True)
    assert len(rows)==60
    assert all(np.isclose(r["variance_ratio"],np.exp(.2)) for r in rows if r["estimand"]=="log_local_variance")
