import numpy as np
import pandas as pd
from analysis.v5.part1_community_context import (
    community,midpoint_gap,moments,fits,PHENOTYPE,
)

def test_excludes_focal_and_no_dispersion_for_one_neighbor():
    raw=pd.DataFrame(dict(accepted_key=["a","a","b","c","a","b"],
        latitude=[0.1]*4+[1.1]*2,longitude=[0.1]*6))
    eligible=raw.copy()
    for i,p in enumerate(PHENOTYPE):eligible[p]=[100.,100.,0.,2.,4.,5.]
    cells=eligible.assign(_latcell=[90]*4+[91]*2,_loncell=180).groupby(
        ["accepted_key","_latcell","_loncell"]).agg(
        **{p:(p,"median") for p in PHENOTYPE},n_photos=("latitude","size")).reset_index()
    for i,p in enumerate(PHENOTYPE):cells["_z"+str(3+i)]=cells[p]
    meta=dict(global_mean={p:0 for p in PHENOTYPE},global_sd={p:1 for p in PHENOTYPE})
    q=community(raw,eligible,cells,meta,1)
    a=q[(q.accepted_key=="a")&(q._latcell==90)].iloc[0]
    assert a.other_rich==2 and a.other_n==2 and a.focal_n==2
    assert abs(a.other_dispersion-np.sqrt(6))<1e-10
    assert q[(q.accepted_key=="a")&(q._latcell==91)].other_dispersion.isna().all()

def test_dyad_summary():
    x=np.arange(8.)[:,None]
    z=midpoint_gap(x)
    assert z.shape==(28,2)
    np.testing.assert_allclose(z[0],[.5,1.])

def test_weighted_recovery():
    rng=np.random.default_rng(10)
    x=rng.normal(size=(100,3));y=x@np.array([.2,.4,-.5])+7
    a,b,v=moments(x,y)
    pred,cond,vif=fits([a[None],b[None],np.array([v])],np.ones((1,1)))
    np.testing.assert_allclose(pred[0],np.array([.2,.4,-.5])*x.std(0)/y.std(),atol=1e-10)
    assert np.isfinite(cond) and vif>=1

def test_rank_failure():
    x=np.ones((20,2));y=np.arange(20.)
    a,b,v=moments(x,y)
    p,_,_=fits([a[None],b[None],np.array([v])],np.ones((1,1)))
    assert np.isnan(p).all()
