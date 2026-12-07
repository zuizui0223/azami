"""Source-free invariants for the direction-neutral Part I extension."""
import numpy as np
from analysis.v5.part1_bidirectional_distance import (
    ANALOGUE_RMS, great_circle, moments, solve, analogue_contrast,
    assemble, estimates, summarize, taxon_weights,
)


def test_geodesic_wrap_and_symmetry():
    a=np.array([[0.,179.],[50.,12.]])
    b=np.array([[0.,-179.],[50.,12.]])
    np.testing.assert_allclose(great_circle(a,b),great_circle(b,a))
    assert 222 < great_circle(a,b)[0] < 223
    assert great_circle(a,b)[1] == 0


def test_partial_slopes_keep_both_signs_and_remove_group_offsets():
    x=np.array([[0.,0.],[0.,1.],[1.,0.],[1.,1.]])
    b=np.array([[2.,-2.,0.,1.],[-1.,1.,2.,0.]])
    y=x@b
    a=moments(x,y)
    c=moments(x+20,y+30)
    result=solve(np.stack([a[0],c[0]]),np.stack([a[1],c[1]]),
                 np.stack([a[2],c[2]]),np.ones(2))
    expected=b*np.std(x,axis=0)[:,None]/np.std(y,axis=0)[None,:]
    np.testing.assert_allclose(result,expected,atol=1e-12)


def test_geography_matched_contrast_is_two_sided():
    x=np.array([[ANALOGUE_RMS*.5,1.],[ANALOGUE_RMS*2,1.01],
                [ANALOGUE_RMS*2,4.],[ANALOGUE_RMS*.5,7.]])
    y=np.repeat(np.array([[2.],[4.],[100.],[50.]]),4,axis=1)
    negative,n=analogue_contrast(x,y)
    positive,_=analogue_contrast(x,-y)
    assert n==1
    np.testing.assert_allclose(negative,-2)
    np.testing.assert_allclose(positive,2)
    assert analogue_contrast(x[:1],y[:1]) is None


def test_node_resampling_preserves_sector_counts():
    sector=np.repeat(np.arange(3),10)
    m=taxon_weights(sector,99,np.random.default_rng(42))
    np.testing.assert_array_equal(m[0],np.ones(30))
    for s in range(3):
        np.testing.assert_array_equal(m[:,sector==s].sum(axis=1),np.full(100,10))


def test_full_pipeline_and_bootstrap_gate():
    rng=np.random.default_rng(45)
    taxa=[]
    for j in range(30):
        x=rng.normal(0,.45,(12,5))
        y=x[:,:3]+rng.normal(0,.1,(12,3))
        geo=np.column_stack([rng.uniform(-30,30,12),rng.uniform(-150,150,12)])
        taxa.append(dict(sector=j//10,x=x,y=y,geo=geo))
    for within in (True,False):
        a=assemble(taxa,within,draws=4)
        fit=estimates(a,np.ones(len(taxa)))
        assert fit.shape==(3,4)
        assert fit[0,0]>0
        rows=summarize(a,1,within,nboot=99)
        assert len(rows)==12
        slope=next(v for v in rows if v["effect"]=="climate_distance" and v["endpoint"]=="joint")
        assert slope["bootstrap_valid"]>=90
        assert slope["lo"]<=slope["hi"]
        assert slope["estimate"]>0
        # Check distinct-taxon support vs resampling identifiability explicitly.
        subset=np.zeros(30)
        subset[[0,1,2,10,11,12]]=1
        assert np.isnan(estimates(a,subset)[0,0])
        assert np.isfinite(estimates(a,subset,resample=True)[0,0])
