"""Signed density-breadth alignment, using only the released scalar KDE curves.
No hard trait categories, model fitting, observer adjustment or inferential tests.
"""
import argparse, hashlib, json
from pathlib import Path
from zipfile import ZipFile
import numpy as np
import pandas as pd

SHA = 'b4a2167948ad3d20b586f33cbc08219b24471f671d32e0c5cffa0825a7dc3a6e'
KEY = ['species','background','adjustment','projection']
COMP = ['climate_kernel','within_TDWG3_record_means','between_TDWG3_within_TDWG1','between_TDWG1','total']
STEP = .25
TOL = 1e-8

def close(x,y):
    np.testing.assert_allclose(x,y,rtol=TOL,atol=TOL)

def moments(w,r,d):
    w=w/w.sum(); r0=r-w@r; d0=d-w@d
    cov=(w*r0)@d0
    sr=np.sqrt(w@(r0*r0)); sd=np.sqrt(w@(d0*d0))
    corr=cov/(sr*sd) if sr*sd>1e-12 else np.nan
    return cov,corr,sr,sd

def main(src,out):
    assert hashlib.sha256(src.read_bytes()).hexdigest()==SHA
    with ZipFile(src) as z:
        assert z.testzip() is None
        receipt=json.loads(z.read('receipt.json'))
        s=pd.read_csv(z.open('summary.csv')); c=pd.read_csv(z.open('scalar_curves.csv'))
    assert receipt['status']=='COMPLETE' and receipt['source']==161089
    assert len(s)==40 and len(c)==1189 and s.status.eq('COMPLETE').all()
    assert not s.duplicated(KEY).any() and not c.duplicated(KEY+['trait_native_SD']).any()
    assert (c[['native_record_ESS','introduced_record_ESS']]>=20).all().all()
    assert np.isfinite(c[['native_density','introduced_density']]).all().all()
    assert (c[['native_density','introduced_density']]>0).all().all()
    idx=s.set_index(KEY); results=[]; curves=[]
    for k,g in c.groupby(KEY,sort=True):
        g=g.sort_values('trait_native_SD').copy(); row=idx.loc[k]
        n=g.native_density.to_numpy(); i=g.introduced_density.to_numpy(); t=g.trait_native_SD.to_numpy()
        close(t/STEP,np.round(t/STEP))
        m=STEP*np.minimum(n,i); cover=m.sum()/row.common_mass
        close(cover,row.curve_display_common_mass)
        w=m/m.sum(); relative=(i-n)/(i+n)
        absolute=i-n
        delta=np.column_stack([g['introduced_'+p]-g['native_'+p] for p in COMP])
        close(delta[:,:4].sum(1),delta[:,4]); covs=[]
        meta=dict(zip(KEY,k)); r=dict(**meta,display_points=len(g),display_common_mass=float(cover),
            display_mean_delta=float(w@delta[:,4]),full_mean_delta=float(row.common_delta_total),
            density_gain_mass_full=float(row.common_density_gain_mass),
            density_loss_mass_full=float(row.common_density_loss_mass),
            mean_relative_density_contrast=float(w@relative))
        for name,h in [('relative',relative),('absolute',absolute)]:
            for j,p in enumerate(COMP):
                cv,co,sr,sd=moments(w,h,delta[:,j]);r[name+'_cov_'+p]=float(cv);r[name+'_r_'+p]=float(co)
            close(sum(r[name+'_cov_'+p] for p in COMP[:-1]),r[name+'_cov_total'])
        # All-space covariance can have an uncertain tail contribution: do not extrapolate.
        r['loss_gain_difference_full']=float(row.density_loss_mean_delta_total-row.density_gain_mean_delta_total)
        # Slope of breadth against trait itself, descriptive linear association.
        _,co,_,_=moments(w,t,delta[:,4]);r['trait_r_breadth_delta']=float(co)
        r['display_broadening_mass']=float(w[delta[:,4]>TOL].sum())
        # Contribution to mean conditional breadth difference, not causal attribution.
        for label in ['loss','gain','same']:
            mass=float(row['common_density_'+label+'_mass']); r[label+'_contribution']=mass*float(row['density_'+label+'_mean_delta_total']) if mass>0 else 0.
        close(sum(r[x+'_contribution'] for x in ['gain','loss','same']),row.common_delta_total)
        results.append(r)
        g['relative_density_contrast']=relative;g['absolute_density_change']=absolute;g['common_display_weight']=w
        for j,p in enumerate(COMP):g['delta_'+p]=delta[:,j]
        curves.append(g)
    a=pd.DataFrame(results); b=pd.concat(curves,ignore_index=True)
    assert len(a)==30 and len(b)==1189
    out.mkdir(parents=True,exist_ok=True)
    a.to_csv(out/'alignment_summary.csv',index=False);b.to_csv(out/'alignment_curves.csv',index=False)
    print(a.loc[a.adjustment.ne('raw'), KEY+['display_common_mass','relative_r_total','absolute_r_total','relative_cov_total','relative_cov_within_TDWG3_record_means','relative_cov_between_TDWG3_within_TDWG1','relative_cov_between_TDWG1','loss_gain_difference_full','loss_contribution','gain_contribution']].round(5).to_string(index=False))
    rec=dict(status='COMPLETE',source_SHA256=SHA,source_observations=161089,source_summary_rows=40,curve_rows=len(b),settings=len(a),min_display_common_mass=float(a.display_common_mass.min()),no_new_fit=True,no_pvalues=True,aggregate_only=True)
    (out/'alignment_receipt.json').write_text(json.dumps(rec,indent=2)+'\n');print(rec)

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--archive',type=Path,required=True);p.add_argument('--out',type=Path,required=True);a=p.parse_args();main(a.archive,a.out)
