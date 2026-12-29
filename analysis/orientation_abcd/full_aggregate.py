"""Aggregate complete winner's production archive with detection identifiers sealed."""
import argparse,json,sys
from pathlib import Path
import pandas as pd
D=Path(__file__).resolve().parent;sys.path.insert(0,str(D.parent/'orientation_production'))
from production import unseal,seal,KEY
def main():
    p=argparse.ArgumentParser()
    for k in ('results','r2-roster','all-roster','out'):p.add_argument('--'+k,type=Path,required=True)
    p.add_argument('--arm',choices=['A','B','D'],required=True);a=p.parse_args()
    rows=[]
    for ns,root in [('orientation-r2',a.r2_roster),('orientation-all',a.all_roster)]:
        s=json.loads((root/'receipt.json').read_text())
        z=[]
        for v in s['shards']:
            j=v['shard'];x=unseal(a.results/f'{ns}-{j:03d}.aesgcm',f'orientation-abcd-{a.arm}-{ns}-{j}',{k:str for k in KEY})
            assert len(x)==v['heads'] and not x.duplicated(KEY).any()
            z.append(x)
        h=pd.concat(z,ignore_index=True);assert not h.duplicated(['queue_id','det_index']).any()
        if ns=='orientation-all':
            expected=unseal(root/'complement-keys.aesgcm','orientation-all-complement-keys-v1',{k:str for k in KEY})
            assert len(h[KEY].merge(expected[KEY],on=KEY,validate='one_to_one'))==len(h)==len(expected)
        rows.append(h)
    assert not set(rows[0].obs_id)&set(rows[1].obs_id)
    h=pd.concat(rows,ignore_index=True);assert len(h)==1255791 and h.photo_id.nunique()==637745 and h.obs_id.nunique()==406582
    assert not h.duplicated(['queue_id','det_index']).any()
    d=h.groupby('obs_id').selected_angle.agg(['median','count']).reset_index().rename(columns={'median':'selected_angle','count':'selected_n_heads'})
    a.out.mkdir(parents=True,exist_ok=True)
    seal(d,a.out/'winner-orientation-observations.aesgcm','orientation-abcd-winner-observations-v1')
    s=dict(winner=a.arm,n_candidates=len(h),n_photos=h.photo_id.nunique(),n_observations=len(d),n_measured_heads=int(h.selected_angle.notna().sum()),n_measured_observations=int(d.selected_angle.notna().sum()),statuses=h.status.value_counts().to_dict())
    (a.out/'coverage.json').write_text(json.dumps(s,indent=2));print(json.dumps(s),flush=True)
if __name__=='__main__':main()
