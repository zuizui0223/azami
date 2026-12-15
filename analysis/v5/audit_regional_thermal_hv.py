"""Validate the aggregate-only regional-thermal-hv artifact. Run with its ZIP path."""
import sys
from zipfile import ZipFile
import pandas as pd
import numpy as np

def verify(z, species, regions, counts):
    d=pd.read_csv(z.open(species+'.csv'))
    assert d.species.eq(species).all()
    assert len(d)==26*(regions+2)
    assert not d.duplicated(['region','rain','temp','mode']).any()
    assert set(d.region)=={'all','ex_NA'}|{f'I{i:03}' for i in range(1,regions+1)}
    for k,s in d.groupby(['mode','rain','temp']):
        s=s.set_index('region')
        for j in ([0,1,2,3] if k[2]==3 else [0,1]):
            field='n'+str(j)
            if j < (2 if k[2]==3 else 1):
                assert s[field].nunique()==1
            else:
                assert s.loc['all',field]==s.loc['I001',field]+s.loc['ex_NA',field]
            assert (s['kept'+str(j)]<=s[field]).all()
    ok=d.status.eq('supported')
    assert ((d.mass>0)==ok).all() and (d.mass<=1.00000001).all()
    cells=d[(d.temp<3)&ok]
    delta=d[(d.temp==3)&ok]
    np.testing.assert_allclose(delta.interaction_pp,delta.high3-delta.high2-delta.high1+delta.high0,atol=1e-8)
    np.testing.assert_allclose(cells.volume_pct,100*(cells.hv1/cells.hv0-1),atol=1e-8)
    for mode in d['mode'].unique():
        m=d[(d.temp<3)&(d.region=='all')&(d['mode']==mode)]
        assert (m.n0.sum(),m.n1.sum())==counts
    if 'metric' in d:
        s=d[ok & d.region.eq('I001')]
        assert d.metric.notna().sum()==len(s)
        assert (s.metric==np.where(s.temp.eq(3),'interaction_pp','volume_pct')).all()
        assert (s.valid_deletes<=s.grid_count).all()
        assert (s.spatial_lo<=s.spatial_hi).all() and (s.delete_min<=s.delete_max).all()
        assert np.isfinite(s[['observer_equal','grid_equal','spatial_lo','spatial_hi']]).all().all()
    m=d[(d.temp==3)&(d.rain<3)]
    print(species,len(d),ok.sum())
    print(m.pivot(index='region',columns=['mode','rain'],values='interaction_pp').round(2).to_string())
    return d

def verify_four(z):
    d = pd.read_csv(z.open("four_arm.csv"))
    fields = ["design","temperature","rain","adjustment"]
    expected = pd.MultiIndex.from_product([
        ["intersection","midpoint"],range(3),range(3),
        ["band","physical","background","joint"]],names=fields)
    assert len(d)==72 and expected.difference(d.set_index(fields).index).empty
    ok = d.status.eq("ok")
    assert ok.any() and d.status.isin(["ok","unsupported"]).all()
    assert ok.equals(d.mass.gt(0)) and d.mass.between(0,1+1e-9).all()
    assert ok.equals(d.strata.gt(0))
    assert d.loc[~ok,["CA_record","CV_record","relative_record"]].isna().all().all()
    s = d[ok]
    assert s.opposite_fraction.between(0,1).all()
    np.testing.assert_allclose(s.opposite_fraction*999,np.round(s.opposite_fraction*999),atol=1e-7)
    for sp in ["CA","CV"]:
        for arm in [sp+"_native",sp+"_NA"]:
            assert (s["records_"+arm]>=30*s.strata).all()
            assert (s["records_"+arm]<=s["available_"+arm]).all()
            for trait in ["high","middle"]:
                assert s[trait+"_"+arm].between(0,1).all()
            for var,axis in [("tmax","t"),("prec","p")]:
                assert (s[var+"_"+arm]>=s[axis+"_low"]-1e-7).all()
                assert (s[var+"_"+arm]<=s[axis+"_high"]+1e-7).all()
        ratio = s["volume_"+sp+"_NA"]/s["volume_"+sp+"_native"]
        np.testing.assert_allclose(s[sp+"_record"],100*(ratio-1),atol=1e-7)
    for unit in ["record","grid","observer"]:
        ratio=(100+s["CV_"+unit])/(100+s["CA_"+unit])
        np.testing.assert_allclose(s["relative_"+unit],100*(ratio-1),atol=1e-7)
    for sp in ["CA","CV","relative"]:
        assert (s[sp+"_lo"]<=s[sp+"_hi"]).all()
    print("four arms",len(s),"supported of",len(d))

if __name__=='__main__':
    with ZipFile(sys.argv[1]) as z:
        assert z.testzip() is None
        if set(z.namelist())-{'partition.csv','holdout.csv'}=={'worldclim_counts.csv','four_arm.csv'}:
            if 'partition.csv' in z.namelist():
                from audit_spatial_volume import audit
                from pathlib import Path
                audit(sys.argv[1],Path(__file__).resolve().parents[2]/'docs/part2_worldclim_four_arm.csv')
            verify_four(z)
            counts = pd.read_csv(z.open('worldclim_counts.csv')).set_index('species')
            assert len(counts)==2 and set(counts.index)=={'vulgare','arvense'}
            tab = pd.read_csv(z.open('four_arm.csv'))
            part = tab[(tab.design=='midpoint') & (tab.adjustment=='band')]
            assert len(part)==9
            for sp,key in [('arvense','CA'),('vulgare','CV')]:
                row=counts.loc[sp]
                assert row.wild>=row.trait_complete>=row.native+row.NA
                for unit in ['native','NA']:
                    assert part['available_'+key+'_'+unit].sum()==row[unit+'_valid']<=row[unit]
            print(counts)
            sys.exit(0)
        assert set(z.namelist()) in (
            {'arvense.csv','vulgare.csv'}, {'arvense.csv','vulgare.csv','four_arm.csv'})
        if 'four_arm.csv' in z.namelist():
            verify_four(z)
        verify(z,'vulgare',6,(21456,16500))
        verify(z,'arvense',3,(28456,16465))
