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

if __name__=='__main__':
    with ZipFile(sys.argv[1]) as z:
        assert z.testzip() is None and set(z.namelist())=={'arvense.csv','vulgare.csv'}
        verify(z,'vulgare',6,(21456,16500))
        verify(z,'arvense',3,(28456,16465))
