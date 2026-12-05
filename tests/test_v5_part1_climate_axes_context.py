import numpy as np
from analysis.v5.part1_climate_axes_context import (
    design, centered_moments, fitted, weight_matrix, weighted_fit,
    assemble, summarize, statistics, NAMES,
)


def test_symmetric_dyad_design():
    rng=np.random.default_rng(98)
    x=rng.normal(size=(2,8,5))
    y=rng.normal(size=(2,8,3))
    geo=rng.uniform(-40,40,(2,8,2))
    a,f,m=design(x,y,geo,0,1,False)
    b,g,n=design(x,y,geo,1,0,False)
    for k in a:
        np.testing.assert_allclose(a[k].reshape(8,8,-1),b[k].reshape(8,8,-1).transpose(1,0,2))
    np.testing.assert_allclose(f.reshape(8,8,-1),g.reshape(8,8,-1).transpose(1,0,2))
    np.testing.assert_allclose(m.reshape(8,8,-1),n.reshape(8,8,-1).transpose(1,0,2))


def test_recover_signed_axis_and_context_interactions():
    rng=np.random.default_rng(21)
    x=rng.normal(size=(500,17))
    b=rng.normal(size=(17,4))
    b[7:12,0]=[-2,1,0,-1,2]
    y=x@b
    aa,bb,v=centered_moments(x+30,y+50)
    out,sd,sy=fitted(aa[None],bb[None],v[None])
    np.testing.assert_allclose(out[0],b,atol=1e-10)
    assert (out[0,7:12,0]<-1e-9).sum()==2
    assert abs(out[0,9,0])<1e-9
    assert (out[0,7:12,0]>1e-9).sum()==2


def test_collinear_design_refuses_estimate():
    x=np.tile(np.arange(20.)[:,None],(1,6))
    y=x[:,:4]
    aa,bb,v=centered_moments(x,y)
    raw,_,_=fitted(aa[None],bb[None],v[None])
    assert np.isnan(raw).all()


def test_bootstrap_weights_share_taxon_nodes():
    a=dict(i=np.array([0,0,1]),j=np.array([1,2,2]))
    w=weight_matrix(a,np.array([[2,3,4],[1,1,1]]))
    np.testing.assert_array_equal(w,[[6,8,12],[1,1,1]])


def test_pipeline_and_both_direction_statistics():
    rng=np.random.default_rng(99)
    taxa=[]
    for i in range(30):
        x=rng.normal(0,.7,(12,5))
        y=x[:,:3]+rng.normal(0,.1,(12,3))
        geo=np.column_stack([rng.uniform(-30,30,12),rng.uniform(-150,150,12)])
        taxa.append(dict(sector=i//10,x=x,y=y,geo=geo))
    a=assemble(taxa,True,draws=24)
    rows,ctx,diag=summarize(a,1,True,nboot=99)
    assert (len(rows),len(ctx),len(diag))==(40,40,2)
    assert all(r["bootstrap_valid"]>=90 for r in rows)
    assert any(r["estimate"]>0 for r in rows if r["model"]=="axis")
    s=np.linspace(.8,1.2,100)
    assert statistics(s)[3]==statistics(-s)[3]
