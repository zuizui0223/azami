"""Partition ALL archived heads, disjoint from running exact R2 job.
No climate, legacy trait, taxon or direction filter in measurement universe.
All restricted inputs/output remain encrypted inside authorized Actions.
"""
import argparse,hashlib,json,sys
from pathlib import Path
import pandas as pd
D=Path(__file__).resolve().parent
sys.path.insert(0,str(D.parent/'orientation_production'))
from production import unseal,seal,KEY,BOX
N=192
CACHE=['tta_pose','validity_p','flowering_p','tta_r_base','tta_r_junction','tta_disagreement']
def shard(x):return int(hashlib.sha256(('orientation-all-complement-v1|'+str(x)).encode()).hexdigest()[:16],16)%N

def main():
    p=argparse.ArgumentParser()
    for k in ('manifests','cache','r2','out'):p.add_argument('--'+k,type=Path,required=True)
    a=p.parse_args();a.out.mkdir(parents=True,exist_ok=True)
    old=json.loads((a.r2/'receipt.json').read_text())
    d=unseal(a.r2/'r2-obs.aesgcm','orientation-r2-cohort-v1',{'obs_id':str})
    assert len(d)==153527 and d.obs_id.is_unique
    r2=set(d.obs_id)
    src=json.loads((a.manifests/'partition_receipt.json').read_text())
    assert (src['heads'],src['photos'],src['nshards'])==(1255791,637745,512)
    rows=[];nh=npht=0
    for j in range(512):
        h=unseal(a.manifests/f'head-{j:04d}.aesgcm',f'azami-outline-input-{j}',{k:str for k in KEY})
        nh+=len(h);npht+=h.photo_id.nunique();rows.append(h[KEY+['selected_image_url']+BOX])
    h=pd.concat(rows,ignore_index=True);del rows
    assert (nh,npht)==(1255791,637745) and not h.duplicated(['queue_id','det_index']).any()
    assert h[KEY].notna().all().all() and h.selected_image_url.str.startswith('https://').all()
    inr2=h.obs_id.isin(r2)
    assert int(inr2.sum())==old['n_heads']==551147
    assert h.loc[inr2,'photo_id'].nunique()==old['n_photos']==264313
    assert h.loc[inr2,'obs_id'].nunique()==153527
    all_obs=h.obs_id.nunique();all_photo=h.photo_id.nunique()
    h=h.loc[~inr2].copy();assert len(h)==704644 and not set(h.obs_id)&r2
    assert all_photo==637745 and h.photo_id.nunique()==373432
    cache=unseal(a.cache/'validity-head-comparisons.aesgcm','orientation-validity-head-comparison-v1',{k:str for k in KEY})
    assert len(cache)==11790 and not cache.duplicated(KEY).any()
    cache=cache.loc[(cache.validity_status=='measured')&cache.tta_pose.notna(),KEY+CACHE]
    h=h.merge(cache,on=KEY,how='left',validate='one_to_one')
    h['cached']=h.tta_pose.notna()&h.validity_p.notna()&h.flowering_p.notna()
    byobs=pd.Series({x:shard(x) for x in h.obs_id.unique()});h['shard']=h.obs_id.map(byobs)
    receipts=[];root=a.out/'receipt';root.mkdir(exist_ok=True)
    # Keys are also frozen so the aggregation can prove exact identity, not just row counts.
    seal(h[KEY+['shard']],root/'complement-keys.aesgcm','orientation-all-complement-keys-v1')
    for j,z in h.groupby('shard',sort=True):
        j=int(j);g=a.out/f'group-{j//8}';g.mkdir(exist_ok=True)
        seal(z,g/f'heads-{j:03d}.aesgcm',f'orientation-all-heads-{j}')
        receipts.append(dict(shard=j,heads=len(z),photos=z.photo_id.nunique(),observations=z.obs_id.nunique(),cached=int(z.cached.sum())))
    assert len(receipts)==N and sum(v['heads'] for v in receipts)==len(h)
    s=dict(status='complete_archived_detection_population_partition',all_heads=nh,all_photos=all_photo,all_observations=all_obs,r2_heads=int(inr2.sum()),r2_photos=old['n_photos'],r2_observations=len(r2),complement_heads=len(h),complement_photos=h.photo_id.nunique(),complement_observations=h.obs_id.nunique(),complement_cached=int(h.cached.sum()),complement_new=int((~h.cached).sum()),shards=receipts)
    (root/'receipt.json').write_text(json.dumps(s,indent=2));print(json.dumps({k:v for k,v in s.items() if k!='shards'}),flush=True)
if __name__=='__main__':main()
