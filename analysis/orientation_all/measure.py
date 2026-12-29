"""Frozen organ-specific model and validity scoring, one download per photo.
Torch 4-rotation batch is numerical equivalence checked before production.
No model retraining, climate input, or angle-dependent selection.
"""
import argparse,hashlib,io,json,sys,time
from pathlib import Path
import numpy as np,pandas as pd
D=Path(__file__).resolve().parent
for root in (D.parent,Path.cwd()/'analysis'):
    for folder in ('orientation_production','orientation_pose','orientation_validation','orientation_view_pose','orientation_validity'):
        sys.path.insert(0,str(root/folder))
from production import unseal,seal,KEY,BOX
CACHE=['tta_pose','validity_p','flowering_p','tta_r_base','tta_r_junction','tta_disagreement']
POSE_SHA='d73fead408de6178da15e1516dc070ae2b0ca7902b45603db1d7dc937bfe7f44'
VALID_SHA='df031a080c14a82c35a905ab3d2fef0e801fbfbb79f5b7404250defdd6df7cb8'
def load_models(pose_dir,valid_path):
    import torch,cv2
    from model import PoseNet
    from validity_model import encoder
    torch.set_num_threads(2);torch.set_num_interop_threads(1);cv2.setNumThreads(1)
    m=PoseNet(pretrained=True)
    b=b''.join(p.read_bytes() for p in sorted(pose_dir.glob('head-*.bin')))
    assert hashlib.sha256(b).hexdigest()==POSE_SHA
    h=torch.load(io.BytesIO(b),weights_only=True,map_location='cpu')
    st=m.state_dict();assert set(h)=={k for k in st if not k.startswith(('stem.','low.','high.'))}
    st.update(h);m.load_state_dict(st);m.eval()
    assert hashlib.sha256(valid_path.read_bytes()).hexdigest()==VALID_SHA
    return m,encoder(),json.loads(valid_path.read_text())
def tta(model,rgb,batched=True):
    import torch,cv2
    from model import transform,tensor,decode
    from axis import angle
    frames=[np.rot90(rgb,k).copy() for k in range(4)]
    if batched:
        ims=[transform(x,np.full((3,2),np.nan)) for x in frames]
        with torch.inference_mode():
            h,*_=model(torch.stack([tensor(i[0]) for i in ims]));kp=decode(h)[0].cpu().numpy()
        coords=[]
        for p,i in zip(kp,ims,strict=True):
            inv=cv2.invertAffineTransform(i[3]);coords.append(p@inv[:,:2].T+inv[:,2])
    else:
        from train_eval import pred
        coords=[pred(model,x)[0] for x in frames]
    def unit(v):
        l=np.linalg.norm(v);return v/l if l>1e-6 else np.array([np.nan,np.nan])
    def inv(v,k):
        x,y=v;return np.array([(x,y),(-y,x),(-x,-y),(y,-x)][k])
    a=np.mean([unit(inv(p[1]-p[0],k)) for k,p in enumerate(coords)],axis=0)
    b=np.mean([unit(inv(p[1]-p[2],k)) for k,p in enumerate(coords)],axis=0)
    if not (np.isfinite(a).all() and np.isfinite(b).all()):return dict(tta_pose=None,tta_r_base=None,tta_r_junction=None,tta_disagreement=None)
    return dict(tta_pose=angle(a),tta_r_base=float(np.linalg.norm(a)),tta_r_junction=float(np.linalg.norm(b)),tta_disagreement=angle(a,b))
def validity(enc,clf,head):
    from PIL import Image
    from validity_model import infer
    crop=head.copy();crop.thumbnail((640,640),Image.Resampling.LANCZOS)
    safe=Image.new('RGB',crop.size);safe.paste(crop)
    buff=io.BytesIO();safe.save(buff,'JPEG',quality=91,optimize=True);buff.seek(0)
    rgb=np.array(Image.open(buff).convert('RGB'))
    return infer(enc,clf,rgb)
def new_head(model,enc,clf,head):
    z=tta(model,np.array(head))
    p,q=validity(enc,clf,head)
    z.update(validity_p=p,flowering_p=q)
    return z
def main():
    ap=argparse.ArgumentParser()
    for k in ('input','out','weights','validity-model'):ap.add_argument('--'+k,type=Path,required=True)
    ap.add_argument('--shard',type=int,required=True);ap.add_argument('--namespace',choices=['orientation-r2','orientation-all'],default='orientation-r2');a=ap.parse_args()
    from PIL import Image
    from concurrent.futures import ThreadPoolExecutor
    import requests
    model,enc,clf=load_models(a.weights,a.validity_model)
    df=unseal(a.input/f'heads-{a.shard:03d}.aesgcm',f'{a.namespace}-heads-{a.shard}',{k:str for k in KEY})
    assert not df.duplicated(KEY).any()
    a.out.mkdir(parents=True,exist_ok=True)
    rows=[]
    for r in df[df.cached].to_dict('records'):
        z={k:r[k] for k in KEY+CACHE};z['status']='cached';rows.append(z)
    def get(g):
        urls=g.selected_image_url.unique();assert len(urls)==1
        for retry in range(3):
            try:
                r=requests.get(urls[0],timeout=(8,25),headers={'User-Agent':'Cirsium-photo-research/1.0 (full archive reproducibility audit)'})
                r.raise_for_status();im=Image.open(io.BytesIO(r.content)).convert('RGB');im.load()
                return g,im
            except Exception:
                if retry<2:time.sleep(.2*(retry+1))
        return g,None
    groups=[g for _,g in df[~df.cached].groupby('photo_id',sort=False)]
    with ThreadPoolExecutor(max_workers=6) as pool:
        for off in range(0,len(groups),32):
            for g,im in pool.map(get,groups[off:off+32]):
                for r in g.to_dict('records'):
                    z={k:r[k] for k in KEY};z['status']='download_failed'
                    if im is None:rows.append(z);continue
                    try:
                        x,y,X,Y=map(float,[r[k] for k in BOX]);dx=X-x;dy=Y-y;w,h=im.size
                        if dx<=0 or dy<=0 or x<0 or y<0 or X>w+1 or Y>h+1:raise ValueError()
                        crop=im.crop((max(0,int(x-.12*dx)),max(0,int(y-.12*dy)),min(w,int(X+.12*dx)),min(h,int(Y+.12*dy))))
                        if min(crop.size)<8:raise ValueError()
                    except Exception:
                        z['status']='box_failed';rows.append(z);continue
                    try:
                        z.update(new_head(model,enc,clf,crop));z['status']='measured' if z['tta_pose'] is not None else 'axis_failed'
                    except Exception as e:
                        z['status']='measurement_failed';z['failure_type']=type(e).__name__
                    rows.append(z)
            if off%256==0:print('shard',a.shard,'new photos finished',min(off+32,len(groups)),'/',len(groups),flush=True)
    out=pd.DataFrame(rows)
    assert len(out)==len(df) and not out.duplicated(KEY).any()
    for k in CACHE:
        if k not in out:out[k]=np.nan
    seal(out,a.out/f'result-{a.shard:03d}.aesgcm',f'{a.namespace}-result-{a.shard}')
    receipt=dict(shard=a.shard,n_heads=len(out),statuses=out.status.value_counts().to_dict())
    (a.out/f'receipt-{a.shard:03d}.json').write_text(json.dumps(receipt))
    print(json.dumps(receipt),flush=True)
if __name__=='__main__':main()
