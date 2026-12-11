"""Reproduce continuous chroma location / annual high-low tail alignment on the original regional roster."""
from pathlib import Path
from zipfile import ZipFile
import argparse,hashlib,json
import numpy as np
import pandas as pd

SHA234='02615e39ee78e2e775d924c4cf0e9a2370cae81139a21614944c73bd2bb866a2'
SHA243='a1abe903f072fad54748e1b3ff971c64a83d937b6745fbe13f2887b872699ec3'
KEY=['species','comparison','scale','region','continent','weight']
TOL=1e-9

def read(path,sha,member):
    assert hashlib.sha256(path.read_bytes()).hexdigest()==sha
    with ZipFile(path) as z:
        assert z.testzip() is None
        assert json.loads(z.read('receipt.json'))['status']=='COMPLETE'
        return pd.read_csv(z.open(member),dtype={'region':str,'continent':str})

def summarize(g):
    d=g.delta.to_numpy();w=g.target_records.to_numpy();p=d>TOL
    h=g.high_residual_lower.to_numpy()>TOL;l=g.low_residual_upper.to_numpy()<-TOL
    return dict(regions=len(g),target_records=int(w.sum()),positive_mean=int(p.sum()),
                positive_high_residual=int(h.sum()),negative_low_residual=int(l.sum()),
                mean_and_high=int((p&h).sum()),all_three=int((p&h&l).sum()),
                positive_mean_record_share=float(w[p].sum()/w.sum()),
                mean_and_high_record_share=float(w[p&h].sum()/w.sum()),
                equal_region_mean=float(d.mean()),median_region_mean=float(np.median(d)),
                target_record_weighted_mean=float(np.average(d,weights=w)),
                high_residual_lower_mean=float(g.high_residual_lower.mean()),
                high_residual_upper_mean=float(g.high_residual_upper.mean()),
                low_residual_lower_mean=float(g.low_residual_lower.mean()),
                low_residual_upper_mean=float(g.low_residual_upper.mean()))

def main(p234,p243,out):
    a=read(p234,SHA234,'regional.csv');b=read(p243,SHA243,'effects.csv')
    assert len(a)==7839 and len(b)==61920
    r=a.loc[a.weight.eq('record')&a.endpoint.eq('mean_chroma')].copy()
    assert len(r)==201 and not r.duplicated(KEY).any() and r.scale.eq('TDWG3').all()
    e=b.loc[b.weight.eq('record')&b.scale.eq('TDWG3')&b.domain.eq('annual3')&b.floor.eq('represented')&b.functional.eq('full')&b.endpoint.isin(['high_chroma','low_chroma'])].copy()
    assert len(e)==402 and not e.duplicated(KEY+['endpoint']).any()
    np.testing.assert_allclose(r.target-r.reference,r.delta,rtol=0,atol=TOL)
    np.testing.assert_allclose(e.actual-e.predicted_upper,e.residual_lower,rtol=0,atol=TOL)
    np.testing.assert_allclose(e.actual-e.predicted_lower,e.residual_upper,rtol=0,atol=TOL)
    j=r
    for pre in ['high','low']:
        c=e.loc[e.endpoint.eq(pre+'_chroma'),KEY+['residual_lower','residual_upper','supported_full_mass','reference_full','target_full']].rename(columns={v:pre+'_'+v for v in ['residual_lower','residual_upper','supported_full_mass','reference_full','target_full']})
        j=j.merge(c,on=KEY,validate='one_to_one');assert len(j)==201
    # Regional direct tail frequencies must agree between the two separately verified archives.
    for pre in ['high','low']:
        q=a.loc[a.weight.eq('record')&a.endpoint.eq(pre+'_chroma'),KEY+['reference','target']].merge(j,on=KEY,validate='one_to_one',suffixes=('_event',''))
        assert len(q)==201
        np.testing.assert_allclose(q.reference_event,q[pre+'_reference_full'],rtol=0,atol=TOL)
        np.testing.assert_allclose(q.target_event,q[pre+'_target_full'],rtol=0,atol=TOL)
    j['positive_mean']=j.delta>TOL;j['positive_high_residual']=j.high_residual_lower>TOL;j['negative_low_residual']=j.low_residual_upper<-TOL
    j['mean_and_high']=j.positive_mean&j.positive_high_residual;j['all_three']=j.mean_and_high&j.negative_low_residual
    rows=[];omissions=[]
    for sp,g in j.groupby('species',sort=True):
        n=g[g.comparison.eq('native_leave_region_out')];i=g[g.comparison.eq('introduced_vs_native')]
        for name,h in [('all_introduced',i),('north_america',i[i.continent.eq('7')]),('outside_north_america',i[~i.continent.eq('7')]),('native_leave_region_out',n)]:
            row=summarize(h);row.update(species=sp,scope=name)
            row['equal_region_mean_excess_vs_native']=row['equal_region_mean']-n.delta.mean()
            row['high_residual_calibrated_lower']=row['high_residual_lower_mean']-n.high_residual_upper.mean()
            row['high_residual_calibrated_upper']=row['high_residual_upper_mean']-n.high_residual_lower.mean()
            rows.append(row)
        # Each omission keeps original reference, climate conditional and support. No refit.
        for level in ['region','continent']:
            for key in sorted(i[level].unique()):
                h=i[i[level].ne(key)]
                if len(h)==0:continue
                row=summarize(h);row.update(species=sp,omitted_scale=level,omitted_group=key)
                row['equal_region_mean_excess_vs_native']=row['equal_region_mean']-n.delta.mean()
                row['high_residual_calibrated_lower']=row['high_residual_lower_mean']-n.high_residual_upper.mean()
                row['high_residual_calibrated_upper']=row['high_residual_upper_mean']-n.high_residual_lower.mean()
                omissions.append(row)
    s=pd.DataFrame(rows);o=pd.DataFrame(omissions)
    assert len(s)==8 and len(o)==131
    out.mkdir(parents=True,exist_ok=True)
    j.to_csv(out/'regional_alignment.csv',index=False);s.to_csv(out/'scope_summary.csv',index=False);o.to_csv(out/'regional_omissions.csv',index=False)
    rec=dict(status='COMPLETE',source_records=161089,original_roster=201,regional_rows=len(j),scope_rows=len(s),omission_rows=len(o),source_sha256={'PR234':SHA234,'PR243':SHA243},record_only=True,annual_only=True,original_support_roster=True,no_new_fit=True,no_pvalues=True,no_causal_inference=True)
    (out/'receipt.json').write_text(json.dumps(rec,indent=2)+'\n')
    print(s.to_string(index=False));print('omit TDWG3',o[o.omitted_scale.eq('region')].groupby('species')[['equal_region_mean','target_record_weighted_mean','high_residual_calibrated_lower','high_residual_calibrated_upper']].agg(['min','max']).to_string())
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--regional',type=Path,required=True);p.add_argument('--transport',type=Path,required=True);p.add_argument('--out',type=Path,required=True);a=p.parse_args();main(a.regional,a.transport,a.out)
