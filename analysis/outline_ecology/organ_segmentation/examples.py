"""Qualitative replay on the three original Fig1 development examples, not in
22-photo training. These motivated earlier work, so not independent hypothesis testing.
"""
import argparse,hashlib,io,json,sys
from pathlib import Path
import cv2,joblib,numpy as np,requests
from PIL import Image,ImageOps
import matplotlib;matplotlib.use('Agg')
import matplotlib.pyplot as plt
from organ_segmenter import *
from organ_shape_prior import features_with_anatomy
ROOT=Path(__file__).resolve().parent.parent
for q in [ROOT,ROOT/'analysis/outline_ecology']:sys.path.insert(0,str(q))
from grabcut_trait_pilot import crop,segment
from corolla_anatomy_v2 import estimate
p=argparse.ArgumentParser();p.add_argument('metadata',type=Path);p.add_argument('model',type=Path);p.add_argument('--cache',type=Path,required=True);p.add_argument('--out',type=Path,required=True);p.add_argument('--shape',action='store_true');a=p.parse_args();a.cache.mkdir(exist_ok=True,parents=True);a.out.mkdir(exist_ok=True,parents=True)
M=[x for x in json.loads(a.metadata.read_text()) if x['photo_id'] in [715873792,662625154,698838342]]
fig,axs=plt.subplots(len(M),5,figsize=(11,7),squeeze=False);model=joblib.load(a.model);results=[]
for j,m in enumerate(M):
 file=a.cache/f"{m['photo_id']}.jpg"
 if not file.exists():
  r=requests.get(m['url'],timeout=(10,60));r.raise_for_status();file.write_bytes(r.content)
 raw=file.read_bytes();assert hashlib.sha256(raw).hexdigest()==m['sha256']
 im=ImageOps.exif_transpose(Image.open(io.BytesIO(raw))).convert('RGB');cr,bb=crop(im,m['measurement']['bbox']);rgb=np.array(cr);bgr=cv2.cvtColor(rgb,cv2.COLOR_RGB2BGR)
 g,_=segment(cr,bb);bw,gw=resize_work(bgr,g);labels,probs=predict(model,features_with_anatomy(bgr,g,estimate(bgr,g)) if a.shape else features(bw,gw),bgr.shape[:2]);t=masks_and_traits(bgr,labels)
 vis=rgb.copy()
 for i,key in enumerate(['head','crown','involucre']):
  mask=t[key];v=rgb.copy();v[~mask]=(v[~mask]*.25+175).astype('uint8');axs[j,i+2].imshow(v)
 axs[j,0].imshow(rgb)
 v=rgb.copy();v[labels==0]=(v[labels==0]*.25+175).astype('uint8')
 for k,col in [(1,[235,96,170]),(2,[32,195,147])]:
  q=labels==k;v[q]=(.5*v[q]+.5*np.array(col)).astype('uint8')
 axs[j,1].imshow(v)
 for i,ax in enumerate(axs[j]):
  ax.axis('off')
  if j==0:ax.set_title(['Original','Organ classes','Whole head','Florets','Involucre'][i])
 axs[j,0].text(.5,-.04,m['taxon'].replace('Cirsium ','C. '),ha='center',transform=axs[j,0].transAxes,fontsize=9)
 axs[j,3].text(.5,-.04,f"C* {t['chroma']:.1f}",ha='center',transform=axs[j,3].transAxes,fontsize=9)
 results.append(dict(photo_id=m['photo_id'],credit=m['attribution'],license=m['license_url'],**{k:v for k,v in t.items() if k not in ['head','crown','involucre']}))
fig.tight_layout();fig.savefig(a.out/'fig1_replay.jpg',dpi=130);(a.out/'fig1_replay.json').write_text(json.dumps(results,indent=2,allow_nan=False));print(results)
