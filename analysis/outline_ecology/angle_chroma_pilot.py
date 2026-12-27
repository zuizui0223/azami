"""Fixed four-shard pilot; aggregate-only, no record IDs or private images exported."""
import gzip,io,json,sys
from pathlib import Path
import cv2,numpy as np,pandas as pd,requests
from PIL import Image
from grabcut_trait_pilot import V,segment,measures,crop,projected
from remeasure_outline import unseal,BOX
cv2.setNumThreads(1)
rows=[]
for shard in [0,1,2,3]:
 d=pd.read_csv(io.BytesIO(gzip.decompress(unseal(Path(f'work/sealed/head-{shard:04d}.aesgcm'),f'azami-outline-input-{shard}'))),dtype=str).iloc[:128]
 for _,g in d.groupby('photo_id',sort=False):
  try:
   r=requests.get(g.selected_image_url.iloc[0],timeout=(10,30));r.raise_for_status();im=Image.open(io.BytesIO(r.content)).convert('RGB')
  except Exception:
   rows.extend([dict(route='download_failed') for _ in range(len(g))]);continue
  for _,f in g.iterrows():
   try:
    cr,b=crop(im,[f[k] for k in BOX]);m,route=segment(cr,b)
    if not np.isfinite(projected(m)):rows.append(dict(route='mask_failed'));continue
    rgb=np.array(cr);old,_=V.MEASURE.central_foreground(cv2.cvtColor(rgb,cv2.COLOR_RGB2BGR))
    a=measures(cv2.cvtColor(rgb,cv2.COLOR_RGB2BGR),old.astype(bool));c=measures(cv2.cvtColor(rgb,cv2.COLOR_RGB2BGR),m)
    W=cr.width;fb=[W-b[2],b[1],W-b[0],b[3]];flip=Image.fromarray(rgb[:,::-1].copy())
    fm,fr=segment(flip,fb);fl=cv2.cvtColor(np.array(flip),cv2.COLOR_RGB2BGR)
    fo,_=V.MEASURE.central_foreground(fl);af=measures(fl,fo.astype(bool));cf=measures(fl,fm)
    z=dict(route=route,mask_iou_flip=float((m&fm[:,::-1]).sum()/max(1,(m|fm[:,::-1]).sum())))
    for k in ['angle','chroma']:
     z.update({k+'_old':a[k],k+'_new':c[k],k+'_old_flip':af[k],k+'_new_flip':cf[k]})
    rows.append(z)
   except Exception:rows.append(dict(route='measurement_failed'))
d=pd.DataFrame(rows);assert len(d)==512
out=Path('work/pilot-public');out.mkdir(parents=True,exist_ok=True)
report=dict(n_attempted=len(d),routes=d.route.value_counts().to_dict(),note='Fixed subset; same crop; candidate uses same floral-pixel rules, PCA sign; no ground truth; mirror repeatability does not establish anatomical or colour accuracy.')
for k in ['angle','chroma']:
 cols=[k+'_'+p for p in ['old','new','old_flip','new_flip']]
 z=d.dropna(subset=cols)
 old=np.abs(z[cols[0]]-z[cols[2]]);new=np.abs(z[cols[1]]-z[cols[3]])
 report[k]=dict(old_finite=int(d[cols[0]].notna().sum()),new_finite=int(d[cols[1]].notna().sum()),paired_mirror_n=len(z),median_old_mirror_error=float(old.median()),median_new_mirror_error=float(new.median()),median_abs_old_new=float(np.abs(z[cols[0]]-z[cols[1]]).median()))
(out/'pilot_summary.json').write_text(json.dumps(report,indent=2));print(json.dumps(report,indent=2))
