"""Authenticate every shard and join canonical, archived observation traits.
Outputs are encrypted; only aggregate counts/diagnostics are printed.
"""
import argparse,gzip,hashlib,io,json,os
from pathlib import Path
import numpy as np
import pandas as pd
from cryptography.hazmat.primitives.ciphers.aead import AESGCM
from measure import ID,KEY,NUM,VERSION,unseal,seal
from remeasure_outline import EXPECTED_HEADS, EXPECTED_PHOTOS
EXPECTED_OBS=406582
OLD_SHA='b49a093c849928c456d6747ec51772b5a6b78debb2ae5eb5dbe2a91b08f66dd7'
OLD_SEALED_SHA='111c8fb668265a623c948b635dea68b5182f0a2be04d91ec03bda056b608eb60'
ANGLE='orientation_angle_degrees_median'
ANGLE_N='orientation_angle_degrees_n_usable_heads'
OLD_C='corolla_lab_chroma_median'
OLD_C_N='corolla_lab_chroma_n_usable_heads'
SHAPE='projected_axis_extent_ratio_median'
def read_old(path):
    b=path.read_bytes()
    assert hashlib.sha256(b).hexdigest()==OLD_SEALED_SHA
    clear=AESGCM(bytes.fromhex(os.environ['AZAMI_MEASUREMENTS_KEY'])).decrypt(
        b[:12],b[12:],b'azami-observation-measurements-v1')
    assert hashlib.sha256(clear).hexdigest()==OLD_SHA
    return pd.read_csv(io.BytesIO(clear),usecols=['obs_id',ANGLE,ANGLE_N,OLD_C,OLD_C_N],dtype={'obs_id':str})
def read_shape(path):
    return pd.read_csv(io.BytesIO(gzip.decompress(unseal(path,'azami-outline-observation-v1'))),dtype={'obs_id':str})
def summaries(d):
    # Same head-level median aggregation as the previous outline run.
    obs=d.groupby('obs_id').agg(n_heads_replay=('status','size'),
        n_primary_chroma=('chroma_primary','count'),chroma_primary_median=('chroma_primary','median'),
        n_anatomical_chroma=('chroma_anatomical','count'),chroma_anatomical_median=('chroma_anatomical','median'),
        anatomical_crown_fraction_median=('anatomical_crown_fraction','median'),
        n_shape_replay=('shape_replay','count'),shape_replay_median=('shape_replay','median'))
    # Sensitivity: each photo has equal weight (not used as primary).
    photo=d.groupby(['obs_id','photo_id'])[['chroma_primary','chroma_anatomical']].median()
    photo=photo.groupby('obs_id').median().add_suffix('_photo_equal_median')
    return obs.join(photo).reset_index()
def join(agg,shape,old):
    for f in (agg,shape,old):
        assert f.obs_id.is_unique and f.obs_id.notna().all()
    assert set(agg.obs_id)==set(shape.obs_id)==set(old.obs_id)
    q=agg.merge(shape,on='obs_id',validate='one_to_one').merge(old,on='obs_id',validate='one_to_one')
    assert q.n_heads.eq(q.n_heads_replay).all()
    for cnt,val in [('n_primary_chroma','chroma_primary_median'),('n_anatomical_chroma','chroma_anatomical_median'),('n_shape_measured',SHAPE)]:
        assert q[cnt].gt(0).eq(q[val].notna()).all()
        assert q[cnt].between(0,q.n_heads).all()
    # Keep exact old angle, including original usability; no new anatomical angle.
    valid=q[ANGLE_N].gt(0)&q[ANGLE].between(0,180)
    q['orientation_final_median']=q[ANGLE].where(valid)
    q['orientation_final_n']=q[ANGLE_N].where(valid,0)
    q['outline_final_median']=q[SHAPE]
    q['chroma_final_median']=q.chroma_primary_median
    return q
def main(root, manifests, shape, old, out):
    rows=[];receipts=[]
    for i in range(512):
        p=root/f'final-traits-group-{i//2}'/str(i)/f'final-{i:04d}.aesgcm'
        d=pd.read_csv(io.BytesIO(gzip.decompress(unseal(p,f'azami-final-traits-head-v1-{i}'))),dtype={k:str for k in ID})
        rec=json.loads((p.parent/'receipt.json').read_text())
        assert rec['version']==VERSION and rec['shard']==i and rec['limit']==0 and rec['n_input']==len(d)
        src=pd.read_csv(io.BytesIO(gzip.decompress(unseal(manifests/f'head-{i:04d}.aesgcm',f'azami-outline-input-{i}'))),dtype=str,keep_default_na=False)
        pd.testing.assert_frame_equal(src[ID].sort_values(KEY).reset_index(drop=True),
                                      d[ID].sort_values(KEY).reset_index(drop=True))
        rows.append(d);receipts.append(rec)
    d=pd.concat(rows,ignore_index=True)
    assert len(d)==EXPECTED_HEADS and not d.duplicated(KEY).any() and d.photo_id.nunique()==EXPECTED_PHOTOS
    q=join(summaries(d),read_shape(shape),read_old(old))
    assert len(q)==EXPECTED_OBS
    out.mkdir(parents=True,exist_ok=True)
    seal(gzip.compress(q.to_csv(index=False).encode(),mtime=0),out/'observations-final.aesgcm','azami-final-traits-observation-v1')
    cols=['orientation_final_median','outline_final_median','chroma_final_median','chroma_anatomical_median']
    paired=q.dropna(subset=[SHAPE,'shape_replay_median'])
    delta=(paired[SHAPE]-paired.shape_replay_median).abs()
    receipt=dict(version=VERSION,heads=len(d),photos=d.photo_id.nunique(),observations=len(q),
      head_status=d.status.value_counts().to_dict(),anatomy_status=d.anatomy_status.value_counts().to_dict(),
      primary_head_chroma=int(d.chroma_primary.notna().sum()),anatomical_head_chroma=int(d.chroma_anatomical.notna().sum()),
      valid_observations={k:int(q[k].notna().sum()) for k in cols},
      complete_primary_observations=int(q[cols[:3]].notna().all(axis=1).sum()),
      shape_replay_matched=len(paired),shape_replay_median_abs_difference=float(delta.median()) if len(delta) else None,
      canonical_outline='verified original GrabCut full remeasurement',orientation='verified archived v2',
      chroma='GrabCut plus frozen v2 floral colour selection',anatomical='separate candidate; not substituted',
      requested_heads_accounted=True)
    (out/'aggregate_receipt.json').write_text(json.dumps(receipt,indent=2))
    print(json.dumps(receipt))
    from export_three_traits import main as export_three
    export_three(out/'observations-final.aesgcm',out)
if __name__=='__main__':
    p=argparse.ArgumentParser()
    for k in ['root','manifests','shape','old','out']:p.add_argument('--'+k,type=Path,required=True)
    a=p.parse_args();main(a.root,a.manifests,a.shape,a.old,a.out)
