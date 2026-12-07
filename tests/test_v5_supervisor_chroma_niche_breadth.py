import numpy as np
from analysis.v5.supervisor_chroma_niche_breadth import moments,breadth,density_predict,transfer,validate

def test_moments_equal_weights():
    x=np.array([[0.,1.],[2.,3.],[4.,5.]])
    mu,var,ess=moments(x,np.ones(3))
    np.testing.assert_allclose(mu,[2,3])
    np.testing.assert_allclose(var,[4,4])
    assert abs(ess-3)<1e-10

def test_breadth_within_regions():
    g=np.repeat(np.arange(9),30)
    x=np.tile(np.linspace(-3,3,30),9)
    X=np.tile(x[:,None],(1,5))
    low=.8*np.exp(-x*x)+.05
    high=(1-low)/2
    p=np.column_stack([low,high,high])
    widths,axes,tests=breadth(X,p,g)
    assert len(tests)==2 and (tests.estimate>0).all() and (tests.holm2<.05).all()

def test_density_and_gate():
    x=np.linspace(-2,2,100)[:,None]
    p=np.column_stack([(x[:,0]+2)/4,(2-x[:,0])/4,np.zeros(len(x))])
    y,d=density_predict(x,p,np.array([[-1.],[1.]]))
    assert y[1,0]>y[0,0]
    np.testing.assert_allclose(y.sum(1),1)
    t=transfer(x,p,x[:10],x[10:20],p[:10],p[10:20],np.repeat(0,10),{"status":"native_prediction_not_validated"},10)
    assert t.status.iloc[0]=="native_prediction_not_validated" and "metric" not in t

def test_native_validation_constant():
    x=np.tile(np.linspace(-2,2,30),10)[:,None]
    g=np.repeat(np.arange(10),30)
    p=np.tile([.2,.6,.2],(300,1))
    # Degenerate baseline has numerical roundoff; the gate must not claim
    # a meaningful validated model.
    v,r=validate(x,p,g)
    assert np.isfinite(r) and v["status"]!="validated"
