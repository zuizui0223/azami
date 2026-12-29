"""Exact v42/v51 R2 cohort; authorized Actions only. No raw export."""
import argparse,json,hashlib,sys
from pathlib import Path
import numpy as np,pandas as pd
D=Path(__file__).resolve().parent
sys.path.insert(0,str(D.parent/'orientation_production'))
from production import unseal,seal,read_axis,KEY,BOX,ANGLE
N_SHARDS=128
CACHE=['tta_pose','validity_p','flowering_p','tta_r_base','tta_r_junction','tta_disagreement']
def main():
    ap=argparse.ArgumentParser()
    for k in ('source','receipt','axis','manifests','cache','out'):ap.add_argument('--'+k,type=Path,required=True)
    a=ap.parse_args()
    from analysis.v5 import part1_v143_v18_regional_covariance as M
    from analysis.v4.s1_climate_trait_hypervolume import PHENOTYPE
    d,prov=M.load_source(a.source,a.receipt,M.EXTRA)
    assert (len(d),d.accepted_key.nunique())==(157822,242)
    raw=pd.read_csv(a.source,usecols=['obs_id','accepted_key','taxon_name'],dtype={'obs_id':str},low_memory=False)
    d['obs_id']=raw.loc[d.index,'obs_id']
    assert d.obs_id.is_unique
    corrected=d.obs_id.map(read_axis(a.axis))
    d=d.loc[np.isfinite(corrected)&corrected.gt(0)].copy()
    d[PHENOTYPE[2]]=corrected.loc[d.index].to_numpy()
    assert (len(d),d.accepted_key.nunique())==(157493,241)
    c,_=M.geo_aggregate(d,1,M.EXTRA)
    assert (c.accepted_key.nunique(),len(c),int(c.n_photos.sum()))==(63,7112,153527)
    keys=sorted(c.accepted_key.unique())
    d=d[d.accepted_key.isin(keys)].copy()
    assert (len(d),d.accepted_key.nunique())==(153527,63)
    d['_latcell']=np.floor(d.latitude+90).astype(int)
    d['_loncell']=np.floor(d.longitude+180).astype(int)
    assert len(d.groupby(['accepted_key','_latcell','_loncell']))==7112
    mp=pd.read_csv(M.S.MAP); assert len(mp)==174 and mp.species.is_unique
    lab=M.resolve(raw,keys,dict(zip(mp.species,mp.scheme+':'+mp.section)))
    d['section']=d.accepted_key.map(dict(zip(keys,lab)))
    z,_=M.standardise_cells(c,M.EXTRA)
    taxa=M.h.eligible_taxa(z)
    for t,(k,g) in zip(taxa,z.groupby('accepted_key',sort=True),strict=True):
        assert t['taxon']==str(k)
        t['x']=np.column_stack([t['x'],g[['_z6','_z7']].to_numpy()])
    beta,L,sup=M.projection(taxa)
    assert sup['qualified_draws']==24 and sup['represented_taxa']==56
    np.testing.assert_allclose([beta[0,0],beta[2,0],beta[4,1]],[.11625,-.18392,.20128],atol=6e-6)
    ids=set(d.obs_id); rows=[]; nh=0; npht=0
    receipt=json.loads((a.manifests/'partition_receipt.json').read_text())
    assert (receipt['heads'],receipt['photos'],receipt['nshards'])==(1255791,637745,512)
    for i in range(512):
        h=unseal(a.manifests/f'head-{i:04d}.aesgcm',f'azami-outline-input-{i}',{k:str for k in KEY})
        nh+=len(h);npht+=h.photo_id.nunique()
        rows.append(h.loc[h.obs_id.isin(ids),KEY+['selected_image_url']+BOX])
    h=pd.concat(rows,ignore_index=True)
    assert (nh,npht)==(1255791,637745) and not h.duplicated(['queue_id','det_index']).any()
    assert h.selected_image_url.str.startswith('https://').all()
    cache=unseal(a.cache/'validity-head-comparisons.aesgcm','orientation-validity-head-comparison-v1',{k:str for k in KEY})
    assert len(cache)==11790 and not cache.duplicated(KEY).any()
    cache=cache.loc[(cache.validity_status=='measured')&cache.tta_pose.notna(),KEY+CACHE]
    h=h.merge(cache,on=KEY,how='left',validate='one_to_one')
    h['cached']=h.tta_pose.notna()&h.validity_p.notna()&h.flowering_p.notna()
    d['shard']=d.obs_id.map(lambda x:int(hashlib.sha256(('orientation-r2-v1|'+x).encode()).hexdigest()[:16],16)%N_SHARDS)
    h=h.merge(d[['obs_id','shard']],on='obs_id',validate='many_to_one')
    a.out.mkdir(parents=True,exist_ok=True);ro=a.out/'cohort';ro.mkdir(exist_ok=True)
    seal(d,ro/'r2-obs.aesgcm','orientation-r2-cohort-v1')
    shards=[]
    for j in range(N_SHARDS):
        p=a.out/f'group-{j//8}';p.mkdir(exist_ok=True)
        v=h[h.shard==j].copy()
        seal(v,p/f'heads-{j:03d}.aesgcm',f'orientation-r2-heads-{j}')
        shards.append(dict(shard=j,heads=len(v),photos=int(v.photo_id.nunique()),cached=int(v.cached.sum()),obs=int(v.obs_id.nunique())))
    s=dict(status='exact_v51_R2_cohort_and_all_archived_boxes',source=prov,n_obs=len(d),n_taxa=63,n_cells=7112,n_heads=len(h),n_photos=int(h.photo_id.nunique()),n_obs_with_boxes=int(h.obs_id.nunique()),n_obs_without_boxes=153527-int(h.obs_id.nunique()),n_cached_heads=int(h.cached.sum()),n_new_heads=int((~h.cached).sum()),original_beta=beta.tolist(),support=sup,section_mapped=int((lab!='unmapped').sum()),shards=shards)
    (ro/'receipt.json').write_text(json.dumps(s,indent=2,allow_nan=False))
    print(json.dumps({k:v for k,v in s.items() if k!='shards'},allow_nan=False),flush=True)
if __name__=='__main__':main()
