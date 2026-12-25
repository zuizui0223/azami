"""Compare frozen legacy mask, GrabCut, SAM 2.1 with a common box prompt.
Reference polygons are coarse, independent visual envelopes, not pixel labels.
No record identifiers or source photos in public output.
"""
import argparse, csv, hashlib, importlib.util, json, math, time, io
from matched_boxes import load_matches
from pathlib import Path
import numpy as np, cv2
from PIL import Image, ImageDraw
import torch
from transformers import Sam2Model, Sam2Processor
D=Path(__file__).resolve().parent
ROOT=D.parent
def legacy_module(path):
 s=importlib.util.spec_from_file_location('legacy_shape',path); m=importlib.util.module_from_spec(s);s.loader.exec_module(m);return m
def comp(mask):
 n,l,s,c=cv2.connectedComponentsWithStats(mask.astype('uint8'),8)
 return (l==1+np.argmax(s[1:,4])) if n>1 else np.zeros_like(mask,dtype=bool)
def projected(mask):
 y,x=np.where(mask)
 if len(x)<20:return float('nan')
 p=np.column_stack((x,y)).astype(float)
 _,v=np.linalg.eigh(np.cov(p.T));q=(p-p.mean(0))@v[:,::-1]
 d=np.ptp(q,axis=0)+1
 return float(d[0]/d[1])
def legacy_mask(m,bgr):
 fg,_=m.central_foreground(bgr);k=max(3,int(round(min(fg.shape)*.055))|1)
 el=cv2.getStructuringElement(cv2.MORPH_ELLIPSE,(k,k))
 return m.largest_central_component(cv2.morphologyEx(cv2.morphologyEx(fg,cv2.MORPH_OPEN,el),cv2.MORPH_CLOSE,el)).astype(bool)
def grabcut(bgr,box):
 x,y,X,Y=map(int,box);mask=np.zeros(bgr.shape[:2],np.uint8)
 bg=np.zeros((1,65),np.float64);fg=bg.copy()
 cv2.setRNGSeed(20261225)
 try:cv2.grabCut(bgr,mask,(x,y,X-x,Y-y),bg,fg,5,cv2.GC_INIT_WITH_RECT)
 except cv2.error:return np.zeros_like(mask,bool)
 return comp(np.isin(mask,[1,3]))
def metrics(mask,ref,ratio=None):
 n=np.count_nonzero(mask&ref);union=np.count_nonzero(mask|ref);r=projected(mask) if ratio is None else ratio; rr=projected(ref)
 return dict(iou=n/union if union else 0,precision=n/max(1,mask.sum()),recall=n/max(1,ref.sum()),ratio=r,reference_ratio=rr,absolute_log_ratio_error=abs(math.log(r/rr)) if np.isfinite(r) and r>0 else float('nan'))
def get_data(private,ref_lines):
 for l in ref_lines:
  i,*xy=l.split(); im=Image.open(private/f'S{int(i):03d}.png').convert('RGB');w,h=im.size
  refimg=Image.new('L',im.size);ImageDraw.Draw(refimg).polygon([(round(float(x)/100*(w-1)),round(float(y)/100*(h-1))) for x,y in (p.split(',') for p in xy)],fill=1)
  mask=np.asarray(refimg).astype(bool);yy,xx=np.where(mask);x,y,X,Y=xx.min(),yy.min(),xx.max()+1,yy.max()+1
  dx=X-x;dy=Y-y
  # A common approximate localisation box, independent of model outputs. Expand 5%; pad context 25%.
  l=max(0,int(x-.25*dx));t=max(0,int(y-.25*dy));r=min(w,int(X+.25*dx));b=min(h,int(Y+.25*dy))
  im=im.crop((l,t,r,b));ref=mask[t:b,l:r]; W,H=im.size
  def clip(a):return [int(np.clip(a[0],1,W-3)),int(np.clip(a[1],1,H-3)),int(np.clip(a[2],3,W-1)),int(np.clip(a[3],3,H-1))]
  box=clip([x-l-.05*dx,y-t-.05*dy,X-l+.05*dx,Y-t+.05*dy])
  # Fixed offset/expansion, no ground truth output use in mask selection.
  jitter=clip([x-l+.03*dx,y-t-.13*dy,X-l+.13*dx,Y-t-.03*dy])
  yield im,ref,box,jitter
def main():
 a=argparse.ArgumentParser();a.add_argument('--private',type=Path,default=D/'private');a.add_argument('--out',type=Path,default=D/'private'/'detector_benchmark');a.add_argument('--legacy',type=Path,default=ROOT.parent/'legacy/ch1_global/v2/52_measure_primary_traits_continuous.py');a.add_argument('--limit',type=int,default=100);a=a.parse_args()
 a.out.mkdir(parents=True,exist_ok=True)
 refs=(a.private/'reference_polygons.txt').read_text(); assert len(refs.splitlines())==100
 refsha=hashlib.sha256(refs.encode()).hexdigest()
 M=legacy_module(a.legacy);torch.set_num_threads(6);cv2.setNumThreads(1);torch.manual_seed(20261225)
 model,loading=Sam2Model.from_pretrained('facebook/sam2.1-hiera-tiny',output_loading_info=True,local_files_only=True)
 print('loading', {k:len(v) for k,v in loading.items() if isinstance(v,list)},flush=True)
 if loading.get('missing_keys') or loading.get('mismatched_keys'):raise RuntimeError('Model weights incomplete')
 proc=Sam2Processor.from_pretrained('facebook/sam2.1-hiera-tiny',local_files_only=True)
 model.eval()
 rows=[];start=time.monotonic()
 for idx,full,fullref,b,detector_iou in load_matches(a.private)[:a.limit]:
  if b is None:
   print(idx,'unmatched',flush=True);continue
  x,y,X,Y=b;dx=X-x;dy=Y-y;w,h=full.size
  l=max(0,int(x-.12*dx));t=max(0,int(y-.12*dy));r=min(w,int(X+.12*dx));bot=min(h,int(Y+.12*dy))
  im=full.crop((l,t,r,bot));buffer=io.BytesIO();im.save(buffer,format='JPEG');buffer.seek(0);im=Image.open(buffer).convert('RGB')
  ref=fullref[t:bot,l:r];W,H=im.size
  def clip(a):return [int(np.clip(a[0],1,W-3)),int(np.clip(a[1],1,H-3)),int(np.clip(a[2],3,W-1)),int(np.clip(a[3],3,H-1))]
  box=clip([x-l,y-t,X-l,Y-t]);jitter=clip([x-l+.05*dx,y-t-.05*dy,X-l+.05*dx,Y-t-.05*dy])
  rgb=np.array(im);bgr=cv2.cvtColor(rgb,cv2.COLOR_RGB2BGR)
  old=legacy_mask(M,bgr)
  # The same old outline with the geometry repaired, independent of segmentation.
  orig=M.shape_measurement(bgr).get('aspect_ratio',float('nan'));flip=M.shape_measurement(cv2.flip(bgr,1)).get('aspect_ratio',float('nan'))
  oldratio=M.finite_mean(orig,flip)
  g=grabcut(bgr,box);gj=grabcut(bgr,jitter)
  inputs=proc(images=im,input_boxes=[[box,jitter]],return_tensors='pt')
  with torch.inference_mode():
   o=model(**inputs,multimask_output=False)
   masks=proc.post_process_masks(o.pred_masks.cpu(),inputs['original_sizes'])[0].numpy()
  assert masks.shape==(2,1,*ref.shape),masks.shape
  s,sj=[x[0].astype(bool) for x in masks]
  for name,m,ratio in [('legacy_original',old,oldratio),('legacy_geometry_fixed',old,None),('grabcut',g,None),('sam2',s,None),('grabcut_jitter',gj,None),('sam2_jitter',sj,None)]:
   fullmask=np.zeros_like(fullref);fullmask[t:bot,l:r]=m
   rows.append(dict(sample_index=idx,detector_iou=detector_iou,method=name,**metrics(fullmask,fullref,ratio)))
  # Save local-only review sheet with independent reference, original and candidates.
  tile=Image.new('RGB',(5*210,230),'white');dr=ImageDraw.Draw(tile)
  for j,(label,mask) in enumerate([('reference',ref),('legacy',old),('GrabCut',g),('SAM2',s),('SAM2 jitter',sj)]):
   vis=rgb.copy();vis[mask]=(vis[mask]*.55+np.array([235,75,40])*.45).astype('uint8')
   p=Image.fromarray(vis);p.thumbnail((205,205));tile.paste(p,(j*210+(210-p.width)//2,20));dr.text((j*210+3,2),label,fill='black')
  tile.save(a.out/f'review_{idx:03d}.jpg')
  with (a.out/'metrics.csv').open('w') as f:
   w=csv.DictWriter(f,fieldnames=rows[0].keys());w.writeheader();w.writerows(rows)
  print(idx,round(time.monotonic()-start,1),*[round(metrics(m,ref)['iou'],3) for m in [old,g,s]],flush=True)
 (a.out/'receipt.json').write_text(json.dumps(dict(n=a.limit,n_matched=len(rows)//6,reference_sha256=refsha,model='facebook/sam2.1-hiera-tiny',model_commit=getattr(model.config,'_commit_hash',None),torch=torch.__version__,opencv=cv2.__version__,seconds=time.monotonic()-start),indent=2))
if __name__=='__main__':main()
