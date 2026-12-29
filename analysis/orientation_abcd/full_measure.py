"""Production implementation of winning non-C arm, exact same algorithms as compare.py.
For C use prior existing full run, not duplicate. Encrypted per-head outputs.
"""
import argparse,json,sys
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import numpy as np,pandas as pd,cv2
from compare import inputs,legacy,segment,FILL,get,load_models,validity,tta,KEY,unseal
D=Path(__file__).resolve().parent
sys.path.insert(0,str(D.parent/'orientation_production'))
from production import seal

def selected(row,im,arm,models):
    z={k:row[k] for k in KEY};z['status']='download_failed';z['selected_angle']=np.nan
    if im is None:return z
    try:head,jpeg,ctx,bb=inputs(row,im)
    except Exception:z['status']='box_failed';return z
    rgb=np.array(head);bgr=cv2.cvtColor(np.array(jpeg),cv2.COLOR_RGB2BGR)
    try:
        mask=None
        if arm in ('B','D'):
            mask,route=segment(jpeg,bb);z['segmentation_route']=route
            if mask.sum()<20:z['status']='mask_failed';return z
        if arm in ('A','B'):
            m,_,state=legacy(bgr,ctx,mask);z['status']=state;z['selected_angle']=m
        else:
            model,enc,clf=models
            p,f=validity(enc,clf,head);z['validity_p']=p
            if p<.5:z['status']='invalid_head';return z
            img=rgb.copy();img[~mask]=FILL
            angle=tta(model,img)['tta_pose']
            z['status']='usable' if angle is not None else 'axis_failed';z['selected_angle']=angle
    except Exception:z['status']='measurement_failed'
    return z

def main():
    p=argparse.ArgumentParser()
    for k in ('input','out','weights','validity-model'):p.add_argument('--'+k,type=Path,required=True)
    p.add_argument('--shard',type=int,required=True);p.add_argument('--namespace',choices=['orientation-r2','orientation-all'],required=True);p.add_argument('--arm',choices=['A','B','D'],required=True);a=p.parse_args()
    df=unseal(a.input/f'heads-{a.shard:03d}.aesgcm',f'{a.namespace}-heads-{a.shard}',{k:str for k in KEY})
    assert not df.duplicated(KEY).any()
    models=load_models(a.weights,a.validity_model) if a.arm=='D' else None
    cv2.setNumThreads(1)
    groups=[g for _,g in df.groupby('photo_id',sort=False)]
    def fetch(g):
        assert g.selected_image_url.nunique()==1
        _,im=get(g.iloc[0].to_dict());return g,im
    rows=[]
    with ThreadPoolExecutor(max_workers=6) as pool:
        for off in range(0,len(groups),32):
            for g,im in pool.map(fetch,groups[off:off+32]):
                for row in g.to_dict('records'):rows.append(selected(row,im,a.arm,models))
            if off%256==0:print('shard',a.shard,'photos',min(off+32,len(groups)),'/',len(groups),flush=True)
    z=pd.DataFrame(rows);assert len(z)==len(df) and not z.duplicated(KEY).any()
    assert z.selected_angle.dropna().between(0,180).all()
    a.out.mkdir(parents=True,exist_ok=True)
    seal(z,a.out/f'{a.namespace}-{a.shard:03d}.aesgcm',f'orientation-abcd-{a.arm}-{a.namespace}-{a.shard}')
    s=dict(arm=a.arm,namespace=a.namespace,shard=a.shard,heads=len(z),statuses=z.status.value_counts().to_dict())
    (a.out/f'{a.namespace}-{a.shard:03d}.json').write_text(json.dumps(s));print(json.dumps(s),flush=True)
if __name__=='__main__':main()
