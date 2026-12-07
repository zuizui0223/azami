import numpy as np
from analysis.v5.supervisor_novel_climate_direction_contributions import direction,partition,analyze
def test_rank_direction():
    p=np.array([.1,.2,.7]);q=np.array([.7,.2,.1])
    assert direction(p,q)>0
    np.testing.assert_allclose(direction(p,q),-direction(q,p),atol=1e-12)
    np.testing.assert_allclose(direction(p,p),0,atol=1e-12)
    np.testing.assert_allclose(direction(.2*p+.8*q,q),.2*direction(p,q),atol=1e-12)
def test_climate_partition_and_attribution():
    rng=np.random.default_rng(32)
    n=240
    x=rng.normal(size=(n,5))
    g=np.tile(np.arange(12),20)
    label=np.r_[np.zeros(120,int),np.ones(120,int)]
    classes=np.full(n,-1,int);classes[label==1]=partition(x[label==1])
    grid=np.linspace(0,60,121)
    mu=25+8*(label==1)*(classes==0)+rng.normal(0,1,n)
    P=np.exp(-.5*((grid[None,:]-mu[:,None])/4)**2);P/=P.sum(1)[:,None]
    rows,curves,s=analyze(P,mu,x,g,label,classes,grid,25,20,35)
    assert len(rows)==4 and rows.cells.sum()==120 and s["additive_direction_error"]<1e-9
    assert rows.loc[rows.group=="N1","direction_pp"].iloc[0]>10
    assert len(curves)==5*len(grid)
