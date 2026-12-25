"""Recover the original box geometry, measure new projected outline, seal outputs.
No raw source records or images are exported in cleartext.
"""
import argparse,csv,gzip,hashlib,io,json,math,os,time,zipfile
from pathlib import Path
from collections import Counter
import cv2,numpy as np,pandas as pd,requests
from PIL import Image,ImageOps
from cryptography.hazmat.primitives.ciphers.aead import AESGCM
EXPECTED_HEADS=1255791
EXPECTED_PHOTOS=637745
BOX=['bbox_x1','bbox_y1','bbox_x2','bbox_y2']
KEY=['queue_id','det_index']
FIELDS=KEY+['photo_id','obs_id','medium_image_url','small_image_url','large_image_url']+BOX
def key():return AESGCM(bytes.fromhex(os.environ['AZAMI_METADATA_KEY']))
def seal(data,path,aad):
 nonce=os.urandom(12);path.write_bytes(nonce+key().encrypt(nonce,data,aad.encode()))
def unseal(path,aad):
 b=path.read_bytes();return key().decrypt(b[:12],b[12:],aad.encode())
def partition(archive,out,nshards):
 out.mkdir(parents=True,exist_ok=True)
 with zipfile.ZipFile(archive) as z:
  name='exhaustive_merged/exhaustive_yolo_crop_metadata.csv'
  with z.open(name) as f:
   d=pd.read_csv(f,dtype=str,usecols=FIELDS,keep_default_na=False)
 assert len(d)==EXPECTED_HEADS and not d.duplicated(KEY).any()
 # All heads from a photo stay in the same shard. Fail rather than guessing URLs.
 assert d.photo_id.nunique()==EXPECTED_PHOTOS
 d['selected_image_url']=d.medium_image_url.where(d.medium_image_url.ne(''),d.small_image_url).where(lambda x:x.ne(''),d.large_image_url)
 assert d.selected_image_url.str.startswith('https://').all()
 d=d[KEY+['photo_id','obs_id','selected_image_url']+BOX]
 s=d.photo_id.map(lambda x:int(hashlib.sha256(x.encode()).hexdigest()[:16],16)%nshards)
 for i in range(nshards):
  f=d.loc[s==i].sort_values(KEY)
  seal(gzip.compress(f.to_csv(index=False).encode(),mtime=0),out/f'head-{i:04d}.aesgcm',f'azami-outline-input-{i}')
 (out/'partition_receipt.json').write_text(json.dumps(dict(heads=len(d),photos=d.photo_id.nunique(),nshards=nshards),indent=2))
def projected(mask):
 y,x=np.where(mask)
 if len(x)<20:return float('nan')
 p=np.column_stack((x,y)).astype(float);_,v=np.linalg.eigh(np.cov(p.T));q=(p-p.mean(0))@v[:,::-1];d=np.ptp(q,axis=0)+1
 return float(d[0]/d[1])
def crop(full,b):
 x,y,X,Y=map(float,b);dx=X-x;dy=Y-y;w,h=full.size
 if dx<=0 or dy<=0 or x<0 or y<0 or X>w+1 or Y>h+1:raise ValueError('box_outside_original_image')
 l=max(0,int(x-.12*dx));t=max(0,int(y-.12*dy));r=min(w,int(X+.12*dx));bot=min(h,int(Y+.12*dy))
 im=full.crop((l,t,r,bot));buf=io.BytesIO();im.save(buf,'JPEG');buf.seek(0);im=Image.open(buf).convert('RGB');W,H=im.size
 if min(W,H)<8:raise ValueError('too_small')
 box=[int(np.clip(x-l,1,W-3)),int(np.clip(y-t,1,H-3)),int(np.clip(X-l,3,W-1)),int(np.clip(Y-t,3,H-1))]
 return im,box
def grab(im,b):
 rgb=np.array(im);image=cv2.cvtColor(rgb,cv2.COLOR_RGB2BGR);x,y,X,Y=b;mask=np.zeros(rgb.shape[:2],np.uint8);bg=np.zeros((1,65),np.float64);fg=bg.copy();cv2.setRNGSeed(20261225)
 cv2.grabCut(image,mask,(x,y,X-x,Y-y),bg,fg,5,cv2.GC_INIT_WITH_RECT)
 m=np.isin(mask,[1,3]);n,l,s,c=cv2.connectedComponentsWithStats(m.astype('uint8'),8)
 return l==1+np.argmax(s[1:,4]) if n>1 else np.zeros_like(m)
def seeded(im,b):
    rgb=np.array(im);image=cv2.cvtColor(rgb,cv2.COLOR_RGB2BGR)
    x,y,X,Y=b;w=X-x;h=Y-y
    if min(w,h)<8:return np.zeros(rgb.shape[:2],bool)
    mask=np.zeros(rgb.shape[:2],np.uint8)
    mask[y:Y,x:X]=cv2.GC_PR_FGD
    # Minimal sure-foreground core and a probable-background inner rim.
    cx=(x+X)//2;cy=(y+Y)//2
    kx=max(1,int(w*.10));ky=max(1,int(h*.10))
    cv2.ellipse(mask,(cx,cy),(kx,ky),0,0,360,cv2.GC_FGD,-1)
    seed=mask==cv2.GC_FGD
    bg=np.zeros((1,65),np.float64);fg=bg.copy();cv2.setRNGSeed(20261225)
    try:cv2.grabCut(image,mask,None,bg,fg,5,cv2.GC_INIT_WITH_MASK)
    except cv2.error:return np.zeros_like(mask,bool)
    m=np.isin(mask,[1,3]);n,l,s,c=cv2.connectedComponentsWithStats(m.astype('uint8'),8)
    if n<=1:return np.zeros_like(mask,bool)
    # Select component overlapping seed; reject seed-only and near-full-box masks.
    ids=l[seed];ids=ids[ids>0]
    if not len(ids):return np.zeros_like(mask,bool)
    m=l==np.bincount(ids).argmax()
    area=m.sum()
    if area<max(20,3*seed.sum(),.08*w*h) or area>.98*w*h:return np.zeros_like(m,bool)
    return m

def get_sam(revision):
 import torch
 from transformers import Sam2Model,Sam2Processor
 torch.set_num_threads(min(4,os.cpu_count() or 1));model,info=Sam2Model.from_pretrained('facebook/sam2.1-hiera-tiny',revision=revision,output_loading_info=True);assert not info['missing_keys'] and not info['mismatched_keys'];model.eval()
 proc=Sam2Processor.from_pretrained('facebook/sam2.1-hiera-tiny',revision=revision)
 def run(im,b):
  inp=proc(images=im,input_boxes=[[b]],return_tensors='pt')
  with torch.inference_mode():o=model(**inp,multimask_output=False)
  m=proc.post_process_masks(o.pred_masks.cpu(),inp['original_sizes'])[0].numpy()
  return m[0,0].astype(bool)
 return run
def remeasure(path,out,shard,method,revision,limit):
 out.mkdir(parents=True,exist_ok=True);cv2.setNumThreads(1)
 df=pd.read_csv(io.BytesIO(gzip.decompress(unseal(path,f'azami-outline-input-{shard}'))),dtype=str)
 if limit:df=df.iloc[:limit]
 run=grab if method=='grabcut' else get_sam(revision)
 sess=requests.Session();sess.headers['User-Agent']='Cirsium-photo-research/1.0 (original image replay)'
 rows=[];start=time.monotonic()
 for _,f in df.groupby('photo_id',sort=False):
  try:
   urls=f.selected_image_url.unique();assert len(urls)==1
   # Replay exact stored URL, not changed image-size variants.
   r=sess.get(urls[0],timeout=(10,40));r.raise_for_status();im=Image.open(io.BytesIO(r.content)).convert('RGB');im.load()
  except Exception:
   for row in f.to_dict('records'):rows.append({**{k:row[k] for k in KEY+['photo_id','obs_id']},'status':'download_failed'})
   continue
  for row in f.to_dict('records'):
   z={k:row[k] for k in KEY+['photo_id','obs_id']}
   try:
    c,b=crop(im,[row[k] for k in BOX]);mask=run(c,b);ratio=projected(mask)
    route='rectangle' if method=='grabcut' else 'sam2'
    if method=='grabcut' and not np.isfinite(ratio):
     mask=seeded(c,b);ratio=projected(mask);route='seeded_rescue'
    z['segmentation_route']=route
    z.update(status='measured' if np.isfinite(ratio) else 'mask_failed',projected_axis_extent_ratio=ratio,mask_fraction=float(mask.mean()),mask_edge_fraction=float(np.concatenate((mask[0],mask[-1],mask[:,0],mask[:,-1])).mean()))
   except Exception:z['status']='measurement_failed'
   rows.append(z)
 result=pd.DataFrame(rows);assert len(result)==len(df)
 seal(gzip.compress(result.to_csv(index=False).encode(),mtime=0),out/f'outline-{shard:04d}.aesgcm',f'azami-outline-output-{shard}')
 counts=result.status.value_counts().to_dict();routes=result.groupby(['status','segmentation_route']).size().to_dict() if 'segmentation_route' in result else {};receipt=dict(shard=shard,method=method,model_revision=revision,n_input=len(df),counts=counts,segmentation_routes={str(k):int(v) for k,v in routes.items()},seconds=time.monotonic()-start,limit=limit)
 (out/'receipt.json').write_text(json.dumps(receipt,indent=2));print(json.dumps(receipt))
if __name__=='__main__':
 p=argparse.ArgumentParser();s=p.add_subparsers(dest='mode',required=True)
 a=s.add_parser('partition');a.add_argument('archive',type=Path);a.add_argument('out',type=Path);a.add_argument('--nshards',type=int,default=512)
 a=s.add_parser('measure');a.add_argument('input',type=Path);a.add_argument('out',type=Path);a.add_argument('--shard',type=int,required=True);a.add_argument('--method',choices=['grabcut','sam2'],required=True);a.add_argument('--revision',required=True);a.add_argument('--limit',type=int,default=0)
 a=p.parse_args()
 if a.mode=='partition':partition(a.archive,a.out,a.nshards)
 else:remeasure(a.input,a.out,a.shard,a.method,a.revision,a.limit)
