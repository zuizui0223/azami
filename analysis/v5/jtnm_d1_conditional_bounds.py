"""Exact descriptive lower bounds on phenotype-conditioned climate displacement.
Original D1 aggregate only; no new ecological fit or raw observations.
"""
import argparse, hashlib, json
from pathlib import Path
from zipfile import ZipFile
import numpy as np
import pandas as pd
SHA='babc3757649f075fe21f65f9022076b9c48c01aa2e9fb2135d5c1ff6c7219143'
KEY=['species','comparison','scale','region','continent']

def run(src,out):
    assert hashlib.sha256(src.read_bytes()).hexdigest()==SHA
    with ZipFile(src) as z:
        assert z.testzip() is None
        d=pd.read_csv(z.open('comparisons.csv'),dtype={'region':str,'continent':str});r=json.load(z.open('receipt.json'))
    assert len(d)==1188 and r['cohort']==161089
    assert not d.duplicated(KEY+['background','weight']).any()
    a=d[d.status=='descriptive'].copy();assert len(a)==227
    a['composition_only_upper']=1-a.common_adjusted_trait_mass
    a['composition_only_exceeded']=a.background_standardized_TV>a.composition_only_upper
    a['mean_conditional_TV_lower']=a.background_and_trait_standardized_TV
    a['alternative_lower']=np.maximum(0,(a.background_standardized_TV-a.composition_only_upper)/a.common_adjusted_trait_mass)
    assert (a.alternative_lower<=a.mean_conditional_TV_lower+1e-8).all()
    for h in (.25,.5):
        a[f'phenotype_mass_TV_gt_{h}_lower']=np.maximum(0,(a.mean_conditional_TV_lower-h)/(1-h))
    a['all_four_supported']=a.groupby(KEY,dropna=False).status.transform('size')==4
    cols=KEY+['background','weight','limited_coverage','shared_background_mass','reference_joint_retained_mass','target_joint_retained_mass','composition_only_upper','composition_only_exceeded','mean_conditional_TV_lower','alternative_lower','phenotype_mass_TV_gt_0.25_lower','phenotype_mass_TV_gt_0.5_lower','all_four_supported']
    q=a[cols].copy();reg=q[(q.scale=='TDWG3')&q.all_four_supported]
    g=reg.groupby(KEY,dropna=False).agg(min_mean_conditional_TV_lower=('mean_conditional_TV_lower','min'),min_mass_gt_025=('phenotype_mass_TV_gt_0.25_lower','min'),min_mass_gt_050=('phenotype_mass_TV_gt_0.5_lower','min'),all_composition_only_exceeded=('composition_only_exceeded','all'),any_limited_coverage=('limited_coverage','max')).reset_index()
    assert len(g)==35
    s=g.groupby(['species','comparison']).agg(regions=('min_mean_conditional_TV_lower','size'),minimum=('min_mean_conditional_TV_lower','min'),mean_minimum=('min_mean_conditional_TV_lower','mean'),maximum=('min_mean_conditional_TV_lower','max'),positive_mass_gt_025=('min_mass_gt_025',lambda x:int((x>0).sum())),positive_mass_gt_050=('min_mass_gt_050',lambda x:int((x>0).sum())),all_four_exceed=('all_composition_only_exceeded','sum'),limited_coverage=('any_limited_coverage','sum')).reset_index()
    c=a.groupby(['comparison','scale']).composition_only_exceeded.agg(['size','sum']).reset_index()
    out.mkdir(parents=True,exist_ok=True)
    for n,v in [('conditions',q),('regional_minima',g),('regional_summary',s),('support_counts',c)]:v.to_csv(out/(n+'.csv'),index=False)
    rec=dict(source_sha256=SHA,source_rows=len(d),supported_rows=len(a),cohort=r['cohort'],regional_all_four=len(g),thresholds=[.25,.5],aggregate_only=True,retrospective=True,confidence_bounds=False,causal=False)
    (out/'receipt.json').write_text(json.dumps(rec,indent=2)+'\n')
    print(c.to_string(index=False));print(s.to_string(index=False))
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--source',type=Path,required=True);p.add_argument('--out',type=Path,required=True);a=p.parse_args();run(a.source,a.out)
