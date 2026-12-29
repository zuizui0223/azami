"""Prediction-blind labels, fixed model, original production head matches."""
import argparse,hashlib,json,sys
from pathlib import Path
import numpy as np,pandas as pd
D=Path(__file__).resolve().parent
sys.path.insert(0,str(D.parent/'orientation_production'))
sys.path.insert(0,str(D.parent/'orientation_blind_evaluation'))
from production import KEY,unseal
from score_blind import stats,paired
LABEL_SHA='7d7554000c1abfbd69884dd6ece3c941dc702aa437802df8bb2ad3bf1c8bb02f'
METHODS=['legacy_replay','pose','view_gate','tta_pose','tta_gate','validity_only','flowering_only']
def main():
    a=argparse.ArgumentParser()
    for k in ['labels','roster','prior','production','fresh','out']:a.add_argument('--'+k,type=Path,required=True)
    a=a.parse_args()
    assert hashlib.sha256(a.labels.read_bytes()).hexdigest()==LABEL_SHA
    lab=pd.read_csv(a.labels);assert len(lab)==360 and lab.review_id.tolist()==[f'F{i:05d}' for i in range(1,361)]
    ref=lab.view.isin(['side','oblique']);assert lab[['base_x','base_y','crown_x','crown_y']].notna().all(axis=1).equals(ref)
    dx=lab.crown_x-lab.base_x;dy=lab.crown_y-lab.base_y
    lab['ref_angle']=np.degrees(np.arccos(-dy/np.hypot(dx,dy)))
    r=unseal(a.fresh/'fresh-roster.aesgcm','orientation-validity-fresh-v1',{k:str for k in KEY})
    old=unseal(a.roster/'blind-review-roster.aesgcm','orientation-blind-review-v1',{k:str for k in KEY})
    h=unseal(a.production/'validity-head-comparisons.aesgcm','orientation-validity-head-comparison-v1',{k:str for k in KEY})
    o=unseal(a.prior/'observation-comparisons.aesgcm','orientation-observation-comparisons-v1',{'obs_id':str})
    assert len(r)==360 and len(h)==11790 and not set(r.obs_id)&set(old.obs_id)
    assert not set(r.photo_id)&set(old.photo_id)
    d=lab.merge(r[['review_id']+KEY],on='review_id',validate='one_to_one').merge(h,on=KEY,validate='one_to_one').merge(o[['obs_id','accepted_key']],on='obs_id',validate='one_to_one')
    assert len(d)==360
    d['direction']=pd.cut(d.ref_angle,[-1,60,120,181],right=False,labels=['up','lateral','down'])
    s=dict(n=len(d),n_ref=int(ref.sum()),ref_taxa=int(d[d.ref_angle.notna()].accepted_key.nunique()),n_taxa=int(d.accepted_key.nunique()),label_source='single blinded AI visual assessor; not independent human reference; approximate image-plane axes only',label_sha256=LABEL_SHA,view_counts=d.view.value_counts().to_dict(),method_stats={m:stats(d,m) for m in METHODS},paired={m:paired(d,'legacy_replay',m) for m in METHODS[1:]},by_direction={},definite_no_head={},by_category={})
    for k,x in d.groupby('direction',observed=True):
        s['by_direction'][str(k)]={m:stats(x,m) for m in METHODS}
    for k,x in d.groupby('view'):
        s['by_category'][str(k)]={m:dict(n=len(x),accepted=int(x[m].notna().sum())) for m in METHODS}
    for m in METHODS:
        s['definite_no_head'][m]=stats(d[d.view.isin(['vegetative','not_head'])],m)
    common=d[d.ref_angle.notna()&d[METHODS].notna().all(axis=1)]
    s['all_common']={m:stats(common,m) for m in METHODS}
    a.out.mkdir(parents=True,exist_ok=True)
    (a.out/'fresh-summary.json').write_text(json.dumps(s,indent=2,allow_nan=False))
    # Pooled only; direction cells include no taxon IDs.
    print(json.dumps({k:v for k,v in s.items() if k not in ['by_category','all_common','by_direction']},allow_nan=False),flush=True)
    print('DIRECTION',json.dumps({k:{m:{'n':v['ref_n'],'accepted':v['ref_accepted'],'median_absolute_error':v['median_absolute_error'],'median_signed_error':v['median_signed_error']} for m,v in x.items()} for k,x in s['by_direction'].items()},allow_nan=False),flush=True)
if __name__=='__main__':main()
