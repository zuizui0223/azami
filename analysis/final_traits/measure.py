"""Full-corpus, protected colour remeasurement. Preserve archived detector keys.

Primary chroma: GrabCut + frozen v2 exclusive colour rule, exactly the
original-view candidate benchmarked on 22 independent photographs.
Anatomical v2 is a separate diagnostic; no per-head method switching.
Angle and canonical outline are joined from verified prior runs.
"""
import argparse, gzip, io, json, sys, time
from pathlib import Path
import cv2
import numpy as np
import pandas as pd
import requests
from PIL import Image

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / 'analysis/outline_ecology'))
sys.path.insert(0, str(ROOT / 'analysis/outline_remeasurement'))
from grabcut_trait_pilot import V, segment, measures, crop, projected
from corolla_anatomy_v2 import estimate
from remeasure_outline import unseal, seal, BOX, KEY
VERSION = 'final-traits-v1'
ID = KEY + ['photo_id','obs_id']
NUM = ['shape_replay','chroma_primary','chroma_anatomical','anatomical_crown_fraction',
       'anatomical_split_score','anatomical_sign_abs','white_pixel_fraction',
       'primary_selected_pixels']
STATUS = ['status','segmentation_route','anatomy_status']
def measure_crop(im, box):
    z = {k: np.nan for k in NUM}
    z.update(status='mask_failed',segmentation_route='unavailable', anatomy_status='not_attempted')
    mask, route = segment(im, box)
    z['segmentation_route'] = route
    rat = projected(mask)
    if not np.isfinite(rat):
        return z
    z['shape_replay'] = rat
    bgr = cv2.cvtColor(np.asarray(im),cv2.COLOR_RGB2BGR)
    a = measures(bgr,mask)
    z['chroma_primary'] = a['chroma']
    z['status'] = 'measured' if np.isfinite(a['chroma']) else 'colour_unassessable'
    z['primary_selected_pixels'] = int(a['selected'].sum())
    floral, masks, _ = V._exclusive_colour_masks(bgr,mask)
    if floral.any():
        z['white_pixel_fraction'] = float(masks['white_or_cream'].sum()/floral.sum())
    # Keep separate, even if primary is missing. Do not select by observed colour.
    try:
        n = estimate(bgr,mask)
        if n is not None:
            z['anatomical_split_score'] = n['split_score']
            z['anatomical_sign_abs'] = abs(n['sign_cue'])
            z['anatomy_status']='measured' if np.isfinite(n['chroma']) else 'ambiguous'
            if np.isfinite(n['chroma']):
                z['chroma_anatomical'] = n['chroma']
                z['anatomical_crown_fraction'] = float(n['crown'].sum()/mask.sum())
        else:
            z['anatomy_status']='unassessable'
    except Exception:
        z['anatomy_status']='measurement_failed'
    return z

def run(path, out, shard, limit=0):
    start=time.monotonic()
    cv2.setNumThreads(1)
    d=pd.read_csv(io.BytesIO(gzip.decompress(unseal(path,f'azami-outline-input-{shard}'))),
                  dtype=str,keep_default_na=False)
    if limit: d=d.iloc[:limit]
    assert not d.duplicated(KEY).any() and d[ID].ne('').all().all()
    rows=[]
    sess=requests.Session()
    sess.headers['User-Agent']='Cirsium-photo-research/1.0 (original image replay)'
    for _,g in d.groupby('photo_id',sort=False):
        try:
            urls=g.selected_image_url.unique()
            assert len(urls)==1
            r=sess.get(urls[0],timeout=(10,40));r.raise_for_status()
            im=Image.open(io.BytesIO(r.content)).convert('RGB');im.load()
        except Exception:
            rows.extend([{**{k:f[k] for k in ID},'status':'download_failed'} for f in g.to_dict('records')])
            continue
        for f in g.to_dict('records'):
            z={k:f[k] for k in ID}
            try:
                cr,b=crop(im,[f[k] for k in BOX])
                z.update(measure_crop(cr,b))
            except Exception:
                z['status']='measurement_failed'
            rows.append(z)
    q=pd.DataFrame(rows).reindex(columns=ID+STATUS+NUM)
    assert len(q)==len(d) and not q.duplicated(KEY).any()
    pd.testing.assert_frame_equal(q[ID].sort_values(KEY).reset_index(drop=True),
                                  d[ID].sort_values(KEY).reset_index(drop=True))
    out.mkdir(parents=True,exist_ok=True)
    seal(gzip.compress(q.to_csv(index=False).encode(),mtime=0),out/f'final-{shard:04d}.aesgcm',
         f'azami-final-traits-head-v1-{shard}')
    rec=dict(version=VERSION,shard=shard,limit=limit,n_input=len(d),
        statuses=q.status.value_counts().to_dict(),
        anatomy_statuses=q.anatomy_status.value_counts().to_dict(),
        routes=q.segmentation_route.value_counts().to_dict(),
        measured={k:int(q[k].notna().sum()) for k in NUM},seconds=time.monotonic()-start)
    (out/'receipt.json').write_text(json.dumps(rec,indent=2))
    print(json.dumps(rec))
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('input',type=Path);p.add_argument('out',type=Path)
    p.add_argument('--shard',type=int,required=True);p.add_argument('--limit',type=int,default=0)
    a=p.parse_args();run(a.input,a.out,a.shard,a.limit)
