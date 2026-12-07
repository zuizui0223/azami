import numpy as np
from analysis.v5.supervisor_water_chroma_peaks import peak_fit
def test_interior_peak_and_trough():
    rng=np.random.default_rng(12)
    g=np.repeat(np.arange(10),40)
    f=rng.uniform(-2,2,len(g))
    z=rng.normal(size=(len(g),3))
    y=10-2*f*f+z@np.array([.1,.2,.3])+np.repeat(rng.normal(size=10),40)+rng.normal(size=len(g))*.15
    r,c=peak_fit(z,f,y,g,1)
    assert r["status"]=="estimated" and r["interior_expected_shape"]
    assert r["p_shape"]<.05 and abs(r["turning_point"])<.2
    assert len(c)==41
    r,_=peak_fit(z,f,-y,g,-1)
    assert r["interior_expected_shape"] and r["p_shape"]<.05
def test_monotonic_not_mountain_and_small_gate():
    rng=np.random.default_rng(13)
    g=np.repeat(np.arange(10),30)
    f=rng.uniform(-2,2,len(g));z=rng.normal(size=(len(g),3))
    y=3*f+rng.normal(size=len(g))*.05
    r,_=peak_fit(z,f,y,g,1)
    assert not r["interior_expected_shape"] and r["p_shape"]==1.
    r,_=peak_fit(z[:20],f[:20],y[:20],g[:20],1)
    assert r["status"]=="insufficient_support"
