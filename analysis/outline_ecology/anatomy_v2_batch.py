"""Re-use the exact 512 protected heads of the prior pilot. Aggregate outputs only.
Flip stability is not accuracy; independent visual labels are evaluated separately.
"""
import argparse,gzip,io,json,math
from pathlib import Path
import cv2,numpy as np,pandas as pd,requests
from PIL import Image
from grabcut_trait_pilot import V,segment,measures,crop,projected
from remeasure_outline import unseal,BOX
from corolla_anatomy_v2 import estimate
cv2.setNumThreads(1)
p=argparse.ArgumentParser();p.add_argument('--shard',type=int,required=True);args=p.parse_args()
shard=args.shard
d=pd.read_csv(io.BytesIO(gzip.decompress(unseal(Path(f'work/sealed/head-{shard:04d}.aesgcm'),f'azami-outline-input-{shard}'))),dtype=str).iloc[:128]
rows=[]
def compute(im,box):
    mask,route=segment(im,box)
    bgr=cv2.cvtColor(np.array(im),cv2.COLOR_RGB2BGR)
    old,_=V.MEASURE.central_foreground(bgr)
    legacy=measures(bgr,old.astype(bool))
    if not np.isfinite(projected(mask)):return route if route else 'mask_failed',legacy,None,None
    return route,legacy,measures(bgr,mask),estimate(bgr,mask)
for _,g in d.groupby('photo_id',sort=False):
    try:
        r=requests.get(g.selected_image_url.iloc[0],timeout=(10,30));r.raise_for_status();im=Image.open(io.BytesIO(r.content)).convert('RGB')
    except Exception:
        rows.extend([dict(route='download_failed') for _ in range(len(g))]);continue
    for _,f in g.iterrows():
        try:
            cr,b=crop(im,[f[k] for k in BOX]);route,a,c,n=compute(cr,b)
            W=cr.width;fb=[W-b[2],b[1],W-b[0],b[3]];flip=Image.fromarray(np.array(cr)[:,::-1].copy())
            _,af,cf,nf=compute(flip,fb)
            z=dict(route=route if c is not None else 'mask_failed')
            for name,m,mf in [('legacy',a,af),('grabcut_old',c,cf),('anatomy',n,nf)]:
                for k in ['angle','chroma']:
                    z[f'{name}_{k}']=m[k] if m else np.nan
                    z[f'{name}_{k}_flip']=mf[k] if mf else np.nan
            if n:
                z['crown_fraction']=float(n['crown'].sum()/(n['crown']|n['base']).sum())
                z['split_score']=n['split_score'];z['sign_cue_abs']=abs(n['sign_cue'])
            rows.append(z)
        except Exception as exc:
            rows.append(dict(route='measurement_failed',error_class=type(exc).__name__))
d=pd.DataFrame(rows);assert len(d)==128
out=Path('work/anatomy-public');out.mkdir(parents=True,exist_ok=True)
def finite(v):return float(v) if np.isfinite(v) else None
report=dict(shard=shard,n_attempted=len(d),routes=d.route.value_counts().to_dict(),note='Same-crop and mirror repeatability, not independent accuracy.',metrics={})
for k in ['angle','chroma']:
    report['metrics'][k]={}
    cols=[f'{m}_{k}{s}' for m in ['legacy','grabcut_old','anatomy'] for s in ['','_flip']]
    d=d.reindex(columns=list(dict.fromkeys([*d.columns,*cols])))
    common=d.dropna(subset=cols)
    for m in ['legacy','grabcut_old','anatomy']:
        c=f'{m}_{k}';f=c+'_flip';z=d.dropna(subset=[c,f]);errs=np.abs(z[c]-z[f]);ecommon=np.abs(common[c]-common[f])
        report['metrics'][k][m]=dict(finite=int(d[c].notna().sum()),paired_flip_n=len(z),flip_median=finite(errs.median()),flip_p90=finite(errs.quantile(.9)),common_n=len(common),common_flip_median=finite(ecommon.median()),common_flip_p90=finite(ecommon.quantile(.9)),common_median_difference_from_legacy=finite(np.abs(common[c]-common['legacy_'+k]).median()))
(out/f'shard-{shard}.json').write_text(json.dumps(report,indent=2,allow_nan=False));print(json.dumps(report,indent=2))
