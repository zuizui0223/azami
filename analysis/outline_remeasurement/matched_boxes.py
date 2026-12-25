"""Recover independent original hidden detector boxes AFTER freezing annotations."""
from pathlib import Path
from zipfile import ZipFile
import csv,json,io,hashlib
import numpy as np
from PIL import Image, ImageDraw
D=Path(__file__).parent;P=D/'private'
def load_matches(p=P):
 z=p/'hidden_predictions.zip'
 assert hashlib.file_digest(z.open('rb'),'sha256').hexdigest()=='94e7582a795d88251bb32534b0a60ed8b66459f4eb8bbe133dafb5f3adff7642'
 assert hashlib.file_digest((p/'reference_polygons.txt').open('rb'),'sha256').hexdigest()==(p/'reference_lock.sha256').read_text().split()[0]
 with ZipFile(z) as f:
  rr=csv.DictReader(io.StringIO(f.read('yolo_crop_metadata.csv').decode('utf-8-sig')))
  det={}
  for r in rr:
   if float(r['yolo_conf'])>=.25:det.setdefault(r['audit_id'],[]).append([float(r['bbox_'+k]) for k in ['x1','y1','x2','y2']])
 key=json.loads((p/'screen_key.json').read_text())
 out=[]
 for j,l in enumerate((p/'reference_polygons.txt').read_text().splitlines(),1):
  i,*xy=l.split();im=Image.open(p/f'S{int(i):03d}.png').convert('RGB');w,h=im.size
  ref=Image.new('L',im.size);ImageDraw.Draw(ref).polygon([(round(float(x)/100*(w-1)),round(float(y)/100*(h-1))) for x,y in (q.split(',') for q in xy)],fill=1)
  ref=np.asarray(ref).astype(bool);yy,xx=np.where(ref);rb=[xx.min(),yy.min(),xx.max()+1,yy.max()+1]
  def iou(b):
   ax=max(0,min(b[2],rb[2])-max(b[0],rb[0]));ay=max(0,min(b[3],rb[3])-max(b[1],rb[1]));inter=ax*ay
   return inter/((b[2]-b[0])*(b[3]-b[1])+(rb[2]-rb[0])*(rb[3]-rb[1])-inter)
  boxes=det.get(key[int(i)-1]['audit_id'],[])
  b=max(boxes,key=iou) if boxes else None
  # This is target matching for one preselected head, not optimising segmentation.
  if b is None or iou(b)<.25:out.append((j,im,ref,None,0 if b is None else iou(b)));continue
  out.append((j,im,ref,b,iou(b)))
 return out
if __name__=='__main__':
 m=load_matches();v=[x[-1] for x in m if x[3] is not None]; print(len(m),len(v),np.median(v),min(v));print('unmatched', [x[0] for x in m if x[3] is None])
