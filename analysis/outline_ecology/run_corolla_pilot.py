import sys,json,hashlib,glob,math,io,requests
from pathlib import Path
from PIL import Image,ImageOps
import cv2,numpy as np,matplotlib.pyplot as plt
D=Path(__file__).resolve().parent
ROOT=D.parents[1]
OUT=D/'corolla_pilot'
OUT.mkdir(exist_ok=True)
sys.path.insert(0,str(D))
from grabcut_trait_pilot import V,segment,crop,measures
from corolla_geometry_pilot import geometry
cv2.setNumThreads(1)
# Hand-marked coarse crown envelopes and anatomical axis endpoints, from raw_grid.png.
REF={
715873792:dict(poly=[[.25,.21],[.34,.13],[.53,.10],[.71,.13],[.82,.21],[.81,.32],[.75,.40],[.60,.36],[.48,.39],[.36,.35],[.30,.29]],base=[.45,.86],tip=[.56,.19]),
662625154:dict(poly=[[.40,.35],[.44,.14],[.54,.17],[.64,.12],[.77,.16],[.85,.28],[.89,.45],[.87,.56],[.88,.69],[.77,.78],[.68,.86],[.56,.87],[.43,.72],[.34,.60],[.34,.46]],base=[.20,.50],tip=[.71,.47]),
698838342:dict(poly=[[.11,.24],[.15,.17],[.26,.13],[.40,.17],[.51,.12],[.65,.12],[.76,.14],[.86,.19],[.91,.20],[.78,.38],[.68,.45],[.57,.50],[.44,.52],[.33,.48],[.23,.41],[.15,.32]],base=[.48,.86],tip=[.45,.26])
}
M=json.loads((ROOT/'manuscripts/integrated_v4_20261218/GEB_v52_GrabCut/figure1_examples.json').read_text())
M=[m for m in M if m['photo_id'] in REF]
fig,axs=plt.subplots(len(M),5,figsize=(13,8));rows=[]
for j,m in enumerate(M):
 pid=m['photo_id'];ref=REF[pid]
 data=requests.get(m['url'],timeout=(10,60));data.raise_for_status()
 if hashlib.sha256(data.content).hexdigest()!=m['sha256']:raise RuntimeError('photo hash mismatch')
 im=ImageOps.exif_transpose(Image.open(io.BytesIO(data.content))).convert('RGB')
 cr,bb=crop(im,m['measurement']['bbox']);rgb=np.array(cr);bgr=cv2.cvtColor(rgb,cv2.COLOR_RGB2BGR)
 old,_=V.MEASURE.central_foreground(bgr);old=old.astype(bool);g,route=segment(cr,bb)
 om=measures(bgr,old);gm=measures(bgr,g)
 # Use frozen v2's signed head-axis calculation on the context-scaled original.
 x,y,X,Y=m['measurement']['bbox'];w,h=im.size;dx=X-x;dy=Y-y
 def pad(p):return (max(0,int(x-p*dx)),max(0,int(y-p*dy)),min(w,int(X+p*dx)),min(h,int(Y+p*dy)))
 orig=np.asarray(im.crop(pad(.12)));ctx=im.crop(pad(1.5));scale=min(1.,320/max(ctx.size))
 b=cv2.cvtColor(orig,cv2.COLOR_RGB2BGR);head=cv2.resize(b,None,fx=scale,fy=scale,interpolation=cv2.INTER_AREA) if scale<1 else b
 fg,_=V.MEASURE.central_foreground(head);ys,xs=np.nonzero(fg);c,eig,_=cv2.PCACompute2(np.column_stack([xs,ys]).astype(np.float32),mean=None,maxComponents=2)
 axis=eig[0].astype(float);axis/=np.linalg.norm(axis);fl,_,_=V._exclusive_colour_masks(head,fg);fy,fx=np.nonzero(fl)
 axis*=1 if np.median((np.column_stack([fx,fy])-c[0])@axis)>=0 else -1
 new=geometry(bgr,g,axis)
 H,W=g.shape;truth=np.zeros(g.shape,np.uint8);poly=(np.array(ref['poly'])*[W,H]).astype(np.int32);cv2.fillPoly(truth,[poly],1);truth=truth.astype(bool)
 # Polygon is an envelope: report regional precision & retention, not pixel IoU.
 lab=cv2.cvtColor(bgr,cv2.COLOR_BGR2LAB).astype(float);ch=np.hypot(lab[:,:,1]-128,lab[:,:,2]-128)
 # Compare against reference crown envelope intersected with GrabCut as a
 # conditional reference; cannot assess GrabCut's own missing pixels.
 core=truth&g
 v=(np.array(ref['tip'])-ref['base'])*[W,H];ra=math.degrees(math.acos(np.clip(-v[1]/np.linalg.norm(v),-1,1)))
 reference=float(np.median(ch[core]))
 row=dict(photo_id=pid,taxon=m['taxon'],sha256=m['sha256'],license=m['license_url'],attribution=m['attribution'],manual_reference=ref,reference_chroma_conditional=reference,reference_angle=ra,archived_angle=m['measurement']['angle'],archived_chroma=m['measurement']['chroma'],grabcut_route=route)
 for k,mask,angle in [('legacy',om['selected'],om['angle']),('grabcut_same_rule',gm['selected'],gm['angle']),('anatomy',new['crown'],new['angle'])]:
  n=int(mask.sum());val=float(np.median(ch[mask])) if n else None
  row[k]=dict(n=n,inside_reference_pct=100*int((mask&truth).sum())/n if n else None,crown_envelope_foreground_retained_pct=100*int((mask&core).sum())/int(core.sum()),chroma=val,chroma_abs_diff=abs(val-reference) if n else None,angle=angle,angle_abs_diff=abs(angle-ra) if np.isfinite(angle) else None)
 rows.append(row)
 for a,title,mask in zip(axs[j],['Raw / reference','Legacy colour','GrabCut + legacy','Anatomical split','GrabCut head'],[None,om['selected'],gm['selected'],new['crown'],g]):
  a.axis('off')
  if j==0:a.set_title(title,fontsize=11)
  if mask is None:
   a.imshow(rgb);a.plot(*np.vstack([poly,poly[0]]).T,color='#00ffff',lw=1.3)
   a.annotate('',xy=np.array(ref['tip'])*[W,H],xytext=np.array(ref['base'])*[W,H],arrowprops=dict(arrowstyle='->',lw=1.5,color='white'))
  else:
   gray=cv2.cvtColor(rgb,cv2.COLOR_RGB2GRAY);vis=np.repeat((gray*.2+255*.8).astype('uint8')[:,:,None],3,axis=2);vis[mask]=rgb[mask];a.imshow(vis)
   if title=='Anatomical split':a.contour(mask.astype(float),levels=[.5],colors=['#008080'],linewidths=.5)
   if title in ('Legacy colour','GrabCut + legacy','Anatomical split'):
    metric=row[{'Legacy colour':'legacy','GrabCut + legacy':'grabcut_same_rule','Anatomical split':'anatomy'}[title]]
    a.text(.5,-.025,f"C* {metric['chroma']:.1f} | inside {metric['inside_reference_pct']:.0f}%",transform=a.transAxes,ha='center',va='top',fontsize=9)
 axs[j,0].text(.5,-.025,f"{m['name']} | ref C* {reference:.1f}",transform=axs[j,0].transAxes,ha='center',va='top',fontsize=9)
fig.tight_layout(h_pad=1.2);fig.savefig(OUT/'comparison.png',dpi=160)
def finite(x):
 if isinstance(x,dict):return {k:finite(v) for k,v in x.items()}
 if isinstance(x,list):return [finite(v) for v in x]
 if isinstance(x,float) and not math.isfinite(x):return None
 return x
(OUT/'results.json').write_text(json.dumps(finite(rows),indent=2,allow_nan=False))
for r in rows:
 print(r['taxon'],r['reference_chroma_conditional'],r['reference_angle'])
 for k in ['legacy','grabcut_same_rule','anatomy']:print(k,r[k])
