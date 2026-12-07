import numpy as np
from scipy.special import softmax
from analysis.v5.supervisor_multiclimate_directional_enrichment import fit,evaluate,analysis

def test_tilt_and_direction():
    rng=np.random.default_rng(71)
    x=rng.normal(size=(240,5))
    z=np.linspace(-3,3,101)
    F=np.column_stack([z,z*z])
    logbase=-z*z/2
    P=softmax(logbase[None,:]+.5*x[:,0,None]*z[None,:]-.12*x[:,1,None]*z[None,:]**2,axis=1)
    b,base=fit(x,P,F)
    pred=np.exp(evaluate(x,b,base,F))
    assert b[1,0]>.3 and b[2,1]<-.05
    assert np.abs(pred-P).sum(1).mean()<.2
    g=np.repeat(np.arange(12),20)
    lab=(x[:,0]>0).astype(int)
    rows,terms,cv,curves=analysis(x,P,g,lab,z,(-1.,0.,1.))
    assert terms[0]["linear_direction_contribution"]>0
    assert cv["mean_logscore_gain"]>0
    assert next(r for r in rows if r["metric"]=="predicted_log_q80_q20")["estimate"]>0

def test_constant_distribution():
    rng=np.random.default_rng(12)
    x=rng.normal(size=(40,5));z=np.linspace(-3,3,81)
    F=np.column_stack([z,z*z])
    P=np.broadcast_to(softmax(-z*z/2),(len(x),len(z))).copy()
    b,_=fit(x,P,F)
    assert np.max(abs(b))<1e-7
