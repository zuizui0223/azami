"""Run with the four-worldclim ZIP and path to the previous compact four-arm CSV."""
import sys
from zipfile import ZipFile
import pandas as pd
import numpy as np


def audit(path, prior):
    with ZipFile(path) as z:
        assert z.testzip() is None
        assert sorted(set(z.namelist())-{'holdout.csv'})==['four_arm.csv','partition.csv','worldclim_counts.csv']
        d=pd.read_csv(z.open('four_arm.csv'))
        p=pd.read_csv(z.open('partition.csv'))
        if 'holdout.csv' in z.namelist():
            from pathlib import Path
            prev=pd.read_csv(Path(prior).with_name('part2_spatial_volume.csv'))
            pd.testing.assert_frame_equal(prev,p,rtol=1e-8,atol=6e-9,check_dtype=False)
            h=pd.read_csv(z.open('holdout.csv'))
            keys=['species','design','degrees','temperature','rain']
            assert len(h)==28 and not h.duplicated(keys).any()
            assert h.attempts.eq(398).all() and h.valid.between(0,398).all()
            focal=h[(h.temperature==0)&(h.rain==2)]
            assert len(focal)==12 and set(focal.degrees)=={5,10,20}
            for field in [s[:-3] for s in h if s.endswith('_lo')]:
                ok=h[field].notna()
                assert (h.loc[ok,field+'_n']<=h.loc[ok,'valid']).all()
                assert (h.loc[ok,field+'_lo']<=h.loc[ok,field]).all()
                assert (h.loc[ok,field]<=h.loc[ok,field+'_hi']).all()
                if field.endswith('_out'):
                    assert h.loc[ok,field+'_lo'].ge(0).all() and h.loc[ok,field+'_hi'].le(100+1e-8).all()
                if field+'_positive' in h:
                    v=h.loc[ok,field+'_positive']
                    assert v.between(0,1).all()
                    count=v*h.loc[ok,field+'_n']
                    np.testing.assert_allclose(count,np.rint(count),atol=1e-7)
            assert (h.gap_pp_n.fillna(0)==h.valid).all()
            assert (focal.equal_volume_pct_n.fillna(0)==focal.valid).all()
            print('PASS: prior spatial estimates and 28 geographic calibration summaries')
    old=pd.read_csv(prior)
    for sp in ['CA','CV']:
        d[sp+'_high_pp']=100*(d['high_'+sp+'_NA']-d['high_'+sp+'_native'])
    pd.testing.assert_frame_equal(old,d[old.columns],atol=6e-7,rtol=1e-9,check_dtype=False)
    key=['design','temperature','rain','species','mode','degrees']
    assert len(p)==324 and not p.duplicated(key).any()
    assert set(p.degrees)=={5,10,20}
    assert set(p['mode'])=={'record','observer','grid'}
    assert set(p.species)=={'CA','CV'}
    np.testing.assert_allclose(100+p.total_pct,(100+p.within_pct)*p.between_multiplier)
    assert np.isfinite(p[['total_pct','within_pct','corrected_pct']]).all().all()
    for arm in ['NA','native']:
        for field in ['coverage','between_trace']:
            assert p[arm+'_'+field].between(0,1+1e-9).all()
    q=p[p.degrees==5]
    assert len(q)==108
    for k in ['jaccard','NA_unique','native_unique','NA_outside','native_outside']:
        assert q[k].between(0,1).all()
    np.testing.assert_allclose(1-q.native_unique,(1-q.NA_unique)*(1+q.total_pct/100))
    np.testing.assert_allclose(q.jaccard,(1-q.native_unique)/(1+q.native_unique+q.total_pct/100))
    assert (p.sort_values('degrees').groupby(key[:-1]).within_pct.count()==3).all()
    print('PASS: previous 72 conditions, 324 spatial partitions, 108 overlaps')


if __name__=='__main__':
    audit(*sys.argv[1:])
