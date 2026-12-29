"""Exact key completeness; all observations measured before any ecological filter."""
import argparse,json,sys
from pathlib import Path
import pandas as pd
D=Path(__file__).resolve().parent;sys.path.insert(0,str(D.parent/'orientation_production'))
from production import unseal,seal,KEY
METHODS=['tta_pose','validity_only','flowering_only']
def run(a):
    s=json.loads((a.roster/'receipt.json').read_text());expected=unseal(a.roster/'complement-keys.aesgcm','orientation-all-complement-keys-v1',{k:str for k in KEY})
    assert len(expected)==s['complement_heads']==704644 and not expected.duplicated(KEY).any()
    rows=[]
    for v in s['shards']:
        j=v['shard'];x=unseal(a.results/f'result-{j:03d}.aesgcm',f'orientation-all-result-{j}',{k:str for k in KEY})
        assert len(x)==v['heads'] and int((x.status=='cached').sum())==v['cached'] and not x.duplicated(KEY).any()
        base=expected.loc[expected.shard==j,KEY]
        assert len(x[KEY].merge(base,on=KEY,validate='one_to_one'))==len(base)==len(x)
        rows.append(x)
    h=pd.concat(rows,ignore_index=True);assert len(h)==704644 and not h.duplicated(KEY).any()
    h['validity_only']=h.tta_pose.where(h.validity_p>=.5)
    h['flowering_only']=h.tta_pose.where((h.validity_p>=.5)&(h.flowering_p>=.5))
    dp=h.groupby('obs_id')[METHODS].median().join(h.groupby('obs_id')[METHODS].count().add_suffix('_n_heads')).reset_index()
    assert len(dp)==s['complement_observations']
    a.out.mkdir(parents=True,exist_ok=True)
    seal(dp,a.out/'complement-observations.aesgcm','orientation-all-complement-obs-v1')
    out=dict(n_heads=len(h),n_photos=h.photo_id.nunique(),n_obs=len(dp),statuses=h.status.value_counts().to_dict(),methods={m:{'n_measured_heads':int(h[m].notna().sum()),'n_measured_observations':int(dp[m].notna().sum())} for m in METHODS})
    (a.out/'coverage.json').write_text(json.dumps(out,indent=2));print(json.dumps(out),flush=True)
if __name__=='__main__':
    p=argparse.ArgumentParser()
    for k in ('roster','results','out'):p.add_argument('--'+k,type=Path,required=True)
    run(p.parse_args())
