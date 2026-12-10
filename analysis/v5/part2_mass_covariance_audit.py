"""Retrospective arithmetic audit of PR241; no new fit or protected records."""
import argparse, hashlib, json, zipfile
from pathlib import Path
import numpy as np
import pandas as pd

SHA = '1781289d828125eaccadc39f1478e2d4ba94c74d3e07e659eb34f855fe3a0681'
KEY = ['species','comparison','scale','region','continent','weight','domain','endpoint']
FIELDS = ['alpha','target_cov','reference_cov','cov_contrast']

def strict_mean(x):
    return float(np.mean(x.to_numpy(float)))

def run(source, out):
    assert hashlib.sha256(source.read_bytes()).hexdigest() == SHA
    with zipfile.ZipFile(source) as z:
        assert z.testzip() is None
        receipt=json.loads(z.read('receipt.json'))
        d=pd.read_csv(z.open('effect_draws.csv'),dtype={'region':str,'continent':str})
    assert len(d)==33540 and receipt['cohort']==161089
    d=d[d.endpoint.str.startswith(('low_','high_','mean_'))].copy()
    assert len(d)==23220 and not d.duplicated(KEY+['replicate']).any()
    a=d.alpha
    assert a.between(-1e-8,1+1e-8).all()
    d['target_cov']=a*(1-a)*d.target_excess_minus_shared
    d['reference_cov']=a*(1-a)*d.reference_excess_minus_shared
    # Exact signed covariance difference without division by small masses.
    d['cov_contrast']=a*d.delta_full-d.shared_contribution
    ok=d.target_cov.notna()&d.reference_cov.notna()
    err=float(np.max(np.abs(d.loc[ok,'target_cov']-d.loc[ok,'reference_cov']-d.loc[ok,'cov_contrast'])))
    assert err<1e-8 and d.cov_contrast.notna().all()
    missing=int((~ok).sum()); missing_mass=float((a*(1-a))[~ok].max()) if missing else 0.
    e=d.groupby(KEY,sort=True)[FIELDS].agg(strict_mean).reset_index()
    assert len(e)==11610
    sk=['species','comparison','scale','weight','domain','endpoint']
    s=e.groupby(sk,sort=True)[FIELDS].agg(strict_mean).reset_index()
    assert len(s)==540
    rows=[]; omissions=[]
    for key,g in e[e.scale.eq('TDWG3')].groupby(['species','weight','domain','endpoint'],sort=True):
        n=g[g.comparison.eq('native_leave_region_out')];i=g[g.comparison.eq('introduced_vs_native')]
        m=dict(zip(['species','weight','domain','endpoint'],key))
        expected=(40,50) if key[0]=='Cirsium arvense' else (37,74)
        assert (len(n),len(i))==expected
        row=dict(**m,native_groups=len(n),introduced_groups=len(i))
        for label,v in [('native',n),('introduced',i)]:
            for col in FIELDS:
                row[label+'_'+col]=strict_mean(v[col])
                row[label+'_'+col+'_finite']=int(v[col].notna().sum())
                if col!='alpha':row[label+'_'+col+'_negative']=int((v[col]<0).sum())
        for col in FIELDS[1:]:
            row['calibrated_'+col]=row['introduced_'+col]-row['native_'+col]
        for label,v,other in [('native',n,i),('introduced',i,n)]:
            for c in sorted(v.continent.unique()):
                k=v[v.continent.ne(c)]
                if k.empty:continue
                r=dict(**m,omitted_range=label,omitted_continent=c,retained=len(k))
                for col in FIELDS[1:]:
                    r['calibrated_'+col]=(strict_mean(other[col])-strict_mean(k[col]) if label=='native' else strict_mean(k[col])-strict_mean(other[col]))
                omissions.append(r)
        rows.append(row)
    cal=pd.DataFrame(rows);om=pd.DataFrame(omissions)
    assert len(cal)==108
    out.mkdir(parents=True,exist_ok=True)
    for name,frame in [('region_covariances',e),('summary',s),('native_calibration',cal),('omissions',om)]:
        frame.to_csv(out/(name+'.csv'),index=False)
    rec=dict(original_SHA256=SHA,source_records=161089,original_comparison_groups=215,linear_endpoints=9,draw_rows=len(d),regional_rows=len(e),summary_rows=len(s),calibration_rows=len(cal),omission_rows=len(om),missing_arm_draw_rows=missing,maximum_missing_component_product=missing_mass,identity_max_error=err,retrospective=True,new_fit=False,causal_inference=False)
    (out/'receipt.json').write_text(json.dumps(rec,indent=2)+'\n')
    print(json.dumps(rec,indent=2))
    print(cal[(cal.endpoint=='low_chroma')&(cal.domain=='flowering3')].to_string(index=False))
    for (sp,weight),g in om[(om.endpoint=='low_chroma')&(om.domain=='flowering3')].groupby(['species','weight']):
        print(sp,weight,'omit cov contrast',g.calibrated_cov_contrast.min(),g.calibrated_cov_contrast.max(),'target cov',g.calibrated_target_cov.min(),g.calibrated_target_cov.max())
    for sp,g in e[(e.scale=='TDWG3')&(e.domain=='flowering3')&(e.endpoint=='low_chroma')].groupby('species'):
        for cmp,q in g.groupby('comparison'):
            x=q.pivot(index='region',columns='weight',values='target_cov')
            print(sp,cmp,'both full negative',int(((x.record<0)&(x.observer<0)).sum()),'all 3 negative',int((x.lt(0).all(1)).sum()),'n',len(x))

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('source',type=Path);p.add_argument('--out',required=True,type=Path);a=p.parse_args();run(a.source,a.out)
