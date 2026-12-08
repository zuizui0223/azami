import numpy as np
from analysis.v5 import part1_grid_free_chelsa_month as F

def test_month_window_wrap_and_annual_reference():
    p=np.tile(np.arange(1.,13.),(3,1))
    t=2*p;r=3*p
    ok,x=F.climate_design(np.array([1.,7.,np.nan]),dict(prec=p,tavg=t,srad=r))
    assert ok.tolist()==[True,True,False]
    a=x["chelsa_derived_annual"];b=x["chelsa_derived_observation_month"];w=x["chelsa_derived_antecedent_window"]
    np.testing.assert_allclose(a[0],[6.5,13,19.5,np.std(t[0]),np.std(p[0])/6.5])
    np.testing.assert_allclose(b[0],[1,2,3,a[0,3],a[0,4]])
    np.testing.assert_allclose(b[1,:3],[7,14,21])
    np.testing.assert_allclose(w[0],[1,2,3,np.std([2,24,22]),np.std([1,12,11])/6.5])
    assert all(np.isnan(v[2]).all() for v in x.values())

def test_dry_window_defined_not_three_month_cv():
    p=np.array([[0.,0.,0.,4.,5.,6.,7.,8.,9.,10.,11.,12.],[0.]*12])
    t=np.ones((2,12));r=2*t
    ok,x=F.climate_design(np.array([3.,3.]),dict(prec=p,tavg=t,srad=r))
    assert ok.tolist()==[True,False]
    assert x["chelsa_derived_antecedent_window"][0,4]==0.
    assert np.isnan(x["chelsa_derived_annual"][1]).all()

def test_equal_taxon_scaling():
    x=np.column_stack([np.array([0.,0.,0.,4.])]*5)
    m,s,w=F.fixed_scales(x,["a","a","a","b"])
    np.testing.assert_allclose(m,2.)
    np.testing.assert_allclose(s,2.)
    np.testing.assert_allclose(w,[1/6,1/6,1/6,1/2])

def test_missing_normal_has_no_imputation():
    p=np.ones((2,12));t=p.copy();r=p.copy();r[0,10]=np.nan
    ok,x=F.climate_design(np.array([1.,1.]),dict(prec=p,tavg=t,srad=r))
    assert ok.tolist()==[False,True]
    assert np.isnan(x["chelsa_derived_observation_month"][0]).all()

def test_physical_temperature_metadata_conversion():
    import pytest
    a=np.array([273.15,283.15,np.nan])
    v,label=F.physical_temperature(a)
    np.testing.assert_allclose(v,[0.,10.,np.nan],atol=1e-10)
    assert label=="K_to_degC"
    v,label=F.physical_temperature(np.array([-10.,25.,np.nan]))
    np.testing.assert_allclose(v,[-10.,25.,np.nan])
    assert label=="already_degC"
    with pytest.raises(ValueError):F.physical_temperature(np.array([1234.,1000.]))
