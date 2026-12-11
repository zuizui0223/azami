"""Independent aggregate audit and residual/overlap comparison of the fixed multivariate run."""
import argparse,hashlib,json
from pathlib import Path
from zipfile import ZipFile
import numpy as np
import pandas as pd

MULTI_SHA='ec5ff74b2b505a79d1a740aac68723d9fe9782d7278b1d5ad2e5128158eaf488'
SINGLE_SHA='f047a23c01fee12c1e91465c95aa367098195091ff867b21d6874405dfd15910'
BASE=['species','background','adjustment','weight','projection']
KEY=BASE+['climate_domain']
TOL=1e-8

def read(p,sha,names):
    assert hashlib.sha256(p.read_bytes()).hexdigest()==sha
    with ZipFile(p) as z:
        assert z.testzip() is None
        r=json.loads(z.read('receipt.json'))
        assert r['status']=='COMPLETE' and r['source']==161089 and r['aggregate_only']
        return r,[pd.read_csv(z.open(n+'.csv')) for n in names]

def main(multi,single,out):
    r,(s,t)=read(multi,MULTI_SHA,['summary','transport'])
    u,(v,)=read(single,SINGLE_SHA,['summary'])
    assert r['completed_settings']==198 and r['rows']=={'summary':198,'transport':396}
    assert len(s)==198 and len(t)==396 and len(v)==90
    assert s.status.eq('COMPLETE').all() and set(t.floor)=={'positive','represented'}
    assert not s.duplicated(KEY).any() and not t.duplicated(KEY+['floor']).any()
    assert not v.duplicated(BASE+['climate_axis']).any()
    for tab in (s,t,v):assert np.isfinite(tab.select_dtypes(include=np.number)).all().all()
    assert s.climate_grid_cells.max()<=r['max_climate_cells']
    errors={}
    def check(name,a,b):
        a,b=np.asarray(a,float),np.asarray(b,float)
        errors[name]=float(np.max(np.abs(a-b),initial=0.))
        assert errors[name]<TOL,(name,errors[name])
    check('trait_common_identity',s.trait_common_mass+s.trait_TV,1.)
    check('shared_excess_TV_identity',s.shared_gain_signed+s.excess_gain_signed,s.trait_TV)
    dm=s.introduced_trait_mean-s.native_trait_mean
    check('shared_excess_mean_identity',s.shared_trait_mean_contribution+s.excess_trait_mean_contribution,dm)
    check('shared_mean_identity',s.shared_trait_mean_contribution,s.climate_common_mass*s.common_climate_trait_mean_shift)
    check('common_mean_delta',s.common_climate_intro_trait_mean-s.common_climate_native_trait_mean,s.common_climate_trait_mean_shift)
    assert (s.common_climate_trait_TV<=s.common_mean_conditional_trait_TV+TOL).all()
    # Same cohort/weights: the scalar phenotype marginal is identical across all climate projections.
    orig=v.loc[v.climate_axis.eq('chelsa_bio12'),BASE+['trait_common_mass','trait_TV','native_trait_mean','introduced_trait_mean']]
    assert len(orig)==18
    replay=s.merge(orig,on=BASE,suffixes=('','_old'),validate='many_to_one');assert len(replay)==198
    for c in ['trait_common_mass','trait_TV','native_trait_mean','introduced_trait_mean']:check('single_replay_'+c,replay[c],replay[c+'_old'])
    # Common mass of two coordinates cannot exceed either marginal common mass.
    d=v.set_index(BASE+['climate_axis']).climate_common_mass
    diffs=[]
    for _,row in s.loc[s.climate_domain.ne('annual_PC3')].iterrows():
        for axis in row.climate_domain.split('+'):
            diffs.append(d.loc[tuple(row[k] for k in BASE)+(axis,)]-row.climate_common_mass)
    assert len(diffs)==360 and min(diffs)>=-TOL
    check('support_mass',t.supported_mass+t.missing_mass,1.)
    check('upper_missing_bound',t.residual_TV_upper,np.minimum(1.,t.residual_TV_lower+t.missing_mass))
    check('gain_residual_upper',t.gain_residual_upper,t.actual_gain_mass-t.predicted_gain_lower)
    check('gain_residual_lower',t.gain_residual_lower,t.actual_gain_mass-t.predicted_gain_lower-t.missing_mass)
    check('gain_prediction_upper',t.predicted_gain_upper,np.minimum(1.,t.predicted_gain_lower+t.missing_mass))
    assert (t.residual_TV_lower>=-TOL).all() and (t.residual_TV_upper<=1+TOL).all() and (t.residual_TV_lower<=t.residual_TV_upper+TOL).all()
    z=t.merge(s,on=KEY+['climate_grid_cells'],validate='many_to_one');assert len(z)==396
    check('baseline_ratio_lower',z.residual_over_baseline_lower,z.residual_TV_lower/z.trait_TV)
    check('baseline_ratio_upper',z.residual_over_baseline_upper,z.residual_TV_upper/z.trait_TV)
    p=t.pivot(index=KEY,columns='floor',values='supported_mass');assert (p.represented<=p.positive+TOL).all()
    z['baseline_comparison']=np.select([z.residual_TV_upper<z.trait_TV-TOL,z.residual_TV_lower>z.trait_TV+TOL],['reduced','increased'],default='ambiguous')
    z['observed_mean_delta']=z.introduced_trait_mean-z.native_trait_mean
    z['supported_mean_residual']=z.supported_actual_mean-z.supported_prediction_mean
    z['shared_mean_fraction']=np.where(abs(z.observed_mean_delta)>TOL,z.shared_trait_mean_contribution/z.observed_mean_delta,np.nan)
    z['shared_gain_fraction']=z.shared_gain_signed/z.trait_TV
    z['maximum_possible_relative_error_reduction']=1-z.residual_over_baseline_lower
    rows=[]
    for k,g in z.groupby(['species','background','projection','floor'],sort=True):
        assert len(g)==11
        rows.append(dict(zip(['species','background','projection','floor'],k))|dict(n=len(g),baseline_TV=float(g.trait_TV.iloc[0]),residual_TV_lower_min=float(g.residual_TV_lower.min()),residual_TV_upper_max=float(g.residual_TV_upper.max()),residual_ratio_lower_min=float(g.residual_over_baseline_lower.min()),supported_mass_min=float(g.supported_mass.min()),common_climate_mass_min=float(g.climate_common_mass.min()),common_climate_mass_max=float(g.climate_common_mass.max()),matched_mean_min=float(g.common_climate_trait_mean_shift.min()),matched_mean_max=float(g.common_climate_trait_mean_shift.max()),matched_TV_min=float(g.common_climate_trait_TV.min()),matched_TV_max=float(g.common_climate_trait_TV.max()),reduced=int(g.baseline_comparison.eq('reduced').sum()),increased=int(g.baseline_comparison.eq('increased').sum()),ambiguous=int(g.baseline_comparison.eq('ambiguous').sum())))
    out.mkdir(parents=True,exist_ok=True)
    z.to_csv(out/'multivariate_transport_comparison.csv',index=False)
    pd.DataFrame(rows).to_csv(out/'multivariate_transport_summary.csv',index=False)
    rec=dict(status='COMPLETE',source=161089,source_sha256=MULTI_SHA,single_axis_sha256=SINGLE_SHA,summary_rows=len(s),transport_rows=len(t),comparison_rows=len(z),group_rows=len(rows),pairwise_marginal_overlap_checks=len(diffs),min_pairwise_marginal_overlap_difference=float(min(diffs)),max_numeric_error=max(errors.values()),errors=errors,no_new_fit=True,aggregate_only=True,no_pvalues=True,no_causal_inference=True)
    (out/'multivariate_transport_audit_receipt.json').write_text(json.dumps(rec,indent=2)+'\n')
    print(json.dumps(rec,indent=2))
    print(pd.DataFrame(rows).query('species=="Cirsium vulgare" and projection=="chroma"').to_string(index=False))
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--multi',type=Path,required=True);p.add_argument('--single',type=Path,required=True);p.add_argument('--out',type=Path,required=True);a=p.parse_args();main(a.multi,a.single,a.out)
