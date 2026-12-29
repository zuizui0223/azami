"""Aggregate exact archived head predictions to observation medians. Private rows sealed."""
import argparse,hashlib,json,sys
from pathlib import Path
import numpy as np,pandas as pd
D=Path(__file__).resolve().parent
sys.path.insert(0,str(D.parent/'orientation_production'))
from production import unseal,seal,KEY,ANGLE,CLIM
METHODS=['tta_pose','validity_only','flowering_only']
def main():
    ap=argparse.ArgumentParser()
    for k in ('cohort','results','out'):ap.add_argument('--'+k,type=Path,required=True)
    a=ap.parse_args()
    s=json.loads((a.cohort/'receipt.json').read_text())
    assert (s['n_obs'],s['n_taxa'],s['n_cells'])==(153527,63,7112)
    d=unseal(a.cohort/'r2-obs.aesgcm','orientation-r2-cohort-v1',{'obs_id':str})
    assert len(d)==153527 and d.obs_id.is_unique
    rows=[]
    for v in s['shards']:
        j=v['shard'];x=unseal(a.results/f'result-{j:03d}.aesgcm',f'orientation-r2-result-{j}',{k:str for k in KEY})
        rec=json.loads((a.results/f'receipt-{j:03d}.json').read_text())
        assert len(x)==v['heads']==rec['n_heads']
        assert int((x.status=='cached').sum())==v['cached']
        assert not x.duplicated(KEY).any()
        rows.append(x)
    h=pd.concat(rows,ignore_index=True)
    assert len(h)==s['n_heads'] and not h.duplicated(['queue_id','det_index']).any()
    assert int(h.photo_id.nunique())==s['n_photos'] and set(h.obs_id)<=set(d.obs_id)
    assert int(h.obs_id.nunique())==s['n_obs_with_boxes']
    h['validity_only']=h.tta_pose.where(h.validity_p>=.5)
    h['flowering_only']=h.tta_pose.where((h.validity_p>=.5)&(h.flowering_p>=.5))
    dp=d.join(h.groupby('obs_id')[METHODS].median(),on='obs_id',validate='one_to_one')
    counts=h.groupby('obs_id')[METHODS].count().add_suffix('_n_heads')
    dp=dp.join(counts,on='obs_id',validate='one_to_one')
    assert len(dp)==153527
    out=dict(n_observations=len(dp),n_taxa=63,n_cells=7112,n_heads=len(h),n_photos=int(h.photo_id.nunique()),head_statuses=h.status.value_counts().to_dict(),n_obs_with_boxes=int(h.obs_id.nunique()),methods={},by_archived_direction={},climate_balance={})
    for m in METHODS:
        q=dp[dp[m].notna()];e=q[m]-q[ANGLE];out['methods'][m]=dict(n_heads=int(h[m].notna().sum()),n_obs=len(q),n_taxa=int(q.accepted_key.nunique()),n_cells=int(q.groupby(['accepted_key','_latcell','_loncell']).ngroups),median_difference=float(e.median()),median_absolute_difference=float(e.abs().median()))
        out['climate_balance'][m]={c:float((q[c].mean()-dp[c].mean())/dp[c].std()) for c in CLIM}
    for k,mask in [('up',dp[ANGLE]<60),('lateral',dp[ANGLE].between(60,120,inclusive='left')),('down',dp[ANGLE]>=120)]:
        q=dp[mask];out['by_archived_direction'][k]={'n':len(q),'retained':{m:int(q[m].notna().sum()) for m in METHODS}}
    a.out.mkdir(parents=True,exist_ok=True)
    seal(dp,a.out/'r2-orientation-observations.aesgcm','orientation-r2-observation-comparison-v1')
    # Head-level details remain in individual sealed artifacts, no raw images.
    (a.out/'coverage.json').write_text(json.dumps(out,indent=2,allow_nan=False))
    print(json.dumps(out,allow_nan=False),flush=True)
if __name__=='__main__':main()
