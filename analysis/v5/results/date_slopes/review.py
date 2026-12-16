"""Verify the two GitHub Actions outputs without needing the observations."""
from pathlib import Path
import numpy as np
import pandas as pd
import sys

root=Path(__file__).resolve().parent
functions=('pooled','between','between_month_adjusted','month_change_between','within','within_month','month_change_within','within_month_year','year_change_within','grid_month','balanced_july','balanced_august','balanced_change','contrib_between','contrib_months','contrib_years','contrib_local','same_cell_year_august_minus_july')
def check(panel):
    path=root/panel
    t=pd.read_csv(path/'slopes.csv')
    s=pd.read_csv(path/'support.csv')
    v=pd.read_csv(path/'checks.csv')
    assert len(t)==600 and len(v)==36 and len(s)==8
    assert set(t.panel)=={panel} and set(s.panel)=={panel} and set(v.panel)=={panel}
    assert not t.duplicated(['species','weight','axis','arm','metric']).any()
    assert t.refits.between(190,199).all() and (t.lo<=t.hi).all() and t.notna().all().all()
    for sp,rows in s.groupby('species'):
        for _,samps in rows.groupby('weight'):
            assert samps.records.sum()=={'global':{'Cirsium vulgare':89810,'Cirsium arvense':99520},'EU_NA':{'Cirsium vulgare':78180,'Cirsium arvense':93423}}[panel][sp]
        assert rows[rows.weight=='overlap'].imbalance.max()<.001
    def eq(x,y):np.testing.assert_allclose(x,y,rtol=1e-8,atol=1e-8)
    mat=t.pivot(index=['species','weight','axis','metric'],columns='arm',values='estimate')
    eq(mat.difference,mat.introduced-mat.native)
    p=t[t.axis!='Cstar'].pivot(index=['species','weight','axis','arm'],columns='metric',values='estimate')
    eq(p.pooled,p.filter(like='contrib_').sum(axis=1))
    eq(p.filter(like='variance_').sum(axis=1),np.where(p.index.get_level_values('arm')=='difference',0,1))
    eq(p.balanced_change,p.balanced_august-p.balanced_july)
    eq(p.month_change_within,p.within_month-p.within)
    eq(p.month_change_between,p.between_month_adjusted-p.between)
    eq(p.year_change_within,p.within_month_year-p.within_month)
    np.testing.assert_allclose(v.reference,v.estimate,atol=1e-4,rtol=1e-5)
    print(panel,'min valid',min(t.refits),'max reference error',abs(v.reference-v.estimate).max())
    return t,s

def report(t,sp='vulgare',axis='BIO4',w='overlap',metrics=functions):
    frame=t[t.species.str.endswith(sp)&t.axis.isin([axis,'Cstar'])&t.weight.eq(w)]
    print(sp,axis,w)
    for k in metrics:
        a=frame[frame.metric==k].set_index('arm')
        print(f'{k:33s} ', ' '.join(f'{a.loc[l].estimate:+.2f} [{a.loc[l].lo:+.2f},{a.loc[l].hi:+.2f}]' for l in ['native','introduced','difference']))
if __name__=='__main__':
    for panel in sys.argv[1:] or ('global','EU_NA'):
        t,s=check(panel)
        print(s[s.weight=='overlap'][['species','arm','records','matched_regions','july_n','august_n','matched_cell_years','matched_cell_year_records','matched_cell_year_blocks','block_ess']].round(2).to_string(index=False))
        report(t)
        for sp,axis,w in [('arvense','BIO4','overlap'),('vulgare','BIO15','overlap'),('vulgare','BIO4','raw')]:
            report(t,sp,axis,w,['between','within','within_month','within_month_year','grid_month','balanced_change','same_cell_year_august_minus_july'])
