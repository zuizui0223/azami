"""Illustrate frozen v2 trait extraction on licensed manually localized photos."""
import json, math, hashlib
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
import numpy as np, cv2
import sys
_here=Path(__file__).resolve().parent if 'Path' in globals() else __import__('pathlib').Path(__file__).resolve().parent
_previous=_here.parent/'v48'
if not _previous.exists(): _previous=_here.parent/'GEB_v48'
sys.path.insert(0,str(_previous))
from measure_examples import D as SOURCE,M,v2,analyze,BOXES
from pathlib import Path
from PIL import Image,ImageDraw
import csv
D=Path(__file__).resolve().parent
ARCHIVE=D.parent/'v47'
if not ARCHIVE.exists(): ARCHIVE=D.parent/'GEB_v47'
ids=[715873792,662625154,42964239,698838342]
labels=['Upward','Sideways','Downward','Pale florets']
metadata={x['photo_id']:x for x in json.loads((SOURCE/'figure1_examples.json').read_text())}
fig=plt.figure(figsize=(8.2,8.0),facecolor='white')
# (a) All actual archived detector outputs from one production record.
archive_path=D/'source.png'
if not archive_path.exists(): archive_path=D.parents[2]/'legacy/v3/reproducibility/figures/source/Figure_1_real_photo_measurement_provenance.png'
assert hashlib.sha256(archive_path.read_bytes()).hexdigest()=='834e10fb4c32e133988fbcbe6cb98c8ce7d5cedc9941593a31a58adc3b318855'
src=Image.open(archive_path).convert('RGB')
raw=Image.open(D/'532420148.jpg').convert('RGB')
assert hashlib.sha256((D/'532420148.jpg').read_bytes()).hexdigest()=='db9683a4cabe88161470ae60860745e1c6cd18bade0e10a344e7bdb7974cdeb2'
measurepath=D/'measurements.csv'
if not measurepath.exists():measurepath=D.parents[2]/'legacy/v3/reproducibility/figures/source/Figure_1_real_photo_measurement_provenance.csv'
r0=next(csv.DictReader(measurepath.open()))
assert r0['photo_id']=='532420148'
# Crop existing archive, do not redraw detector/measurement overlays.
crops=[raw,src.crop((101,360,641,1080)),src.crop((129,1260,612,1950)),
       src.crop((570,2364,970,2805)),src.crop((1693,1260,2176,1950)),src.crop((2475,1260,2958,1950))]
for j in [1,2,4,5]: ImageDraw.Draw(crops[j]).rectangle((0,0,60,65),fill='white')
labels0=['Field photograph','YOLO detection','Head crop','Orientation','Floral pixels','Aspect ratio']
values=['','Confidence 0.88','','Angle 0.7°','C* = 33.3','H/W = 1.59']
fig.text(.03,.971,'(a) From a field photograph to numerical phenotypes',fontsize=11.6,fontweight='bold')
gs=fig.add_gridspec(1,6,left=.03,right=.985,top=.927,bottom=.745,wspace=.12)
for j,(im,l,v) in enumerate(zip(crops,labels0,values)):
 a=fig.add_subplot(gs[0,j]);a.imshow(im);a.axis('off');a.set_title(l,fontsize=8.5,fontweight='bold',pad=5)
 if v:a.text(.5,-.06,v,transform=a.transAxes,ha='center',va='top',fontsize=8.5,color='#244B59',fontweight='bold')
 if j<3:
  # arrow between raw photograph, detected box, and crop;
  # measurement outputs thereafter are parallel.
  a.text(1.045,.5,'→',transform=a.transAxes,va='center',ha='center',fontsize=11,color='#405C65')
fig.text(.03,.702,r'Usable heads $\rightarrow$ observation medians',fontsize=8.2,color='#244B59')
fig.text(.985,.702,r'Archived production record: $C.\ pannonicum$',ha='right',fontsize=8,color='#555555')
fig.text(.03,.667,'(b) Quantifying contrasting flower heads',fontsize=11.6,fontweight='bold')
g=fig.add_gridspec(3,4,left=.155,right=.985,top=.625,bottom=.045,wspace=.08,hspace=.34,height_ratios=[1.35,1,1])
base_axes=len(fig.axes)
meta=[]
for j,(id,title) in enumerate(zip(ids,labels)):
 r,(im,tight,ctx)=analyze(id,BOXES[id])
 assert all(r[k]=='usable' for k in ['orientation_status','colour_status','shape_status'])
 m=metadata[id];assert m['sha256']==hashlib.sha256((SOURCE/'large'/f'{id}.jpg').read_bytes()).hexdigest();m['measurement']=r;meta.append(m)
 a=fig.add_subplot(g[0,j]);a.imshow(cv2.cvtColor(tight,cv2.COLOR_BGR2RGB));a.set_title(title,fontsize=10,fontweight='bold',pad=5)
 scale=min(1.,320/max(ctx.shape[:2]));head=cv2.resize(tight,None,fx=scale,fy=scale,interpolation=cv2.INTER_AREA) if scale<1 else tight
 fg,_=M.central_foreground(head);ys,xs=np.nonzero(fg);coords=np.column_stack([xs,ys]).astype(np.float32);center,eig,_=cv2.PCACompute2(coords,mean=None,maxComponents=2);axis=eig[0].astype(float);axis/=np.linalg.norm(axis);fl,_,_=v2._exclusive_colour_masks(head,fg);yy,xx=np.nonzero(fl);center=center[0];axis*=1 if np.median((np.column_stack([xx,yy])-center)@axis)>=0 else -1
 assert abs(math.degrees(math.acos(np.clip(-axis[1],-1,1)))-r['original_angle'])<.01
 h,w=head.shape[:2];H,W=tight.shape[:2];c=center*np.array([W/w,H/h]);v=axis*np.array([W/w,H/h])*min(w,h)*.35
 a.annotate('',xy=c+v,xytext=c-v*.35,arrowprops=dict(arrowstyle='-|>',lw=2.1,color='white',mutation_scale=15,shrinkA=0,shrinkB=0))
 a.annotate('',xy=c+[0,-np.linalg.norm(v)],xytext=c,arrowprops=dict(arrowstyle='->',lw=1.15,color='white',linestyle='--',mutation_scale=10))
 a.text(.03,.04,f"{r['angle']:.0f}°",transform=a.transAxes,fontsize=11,fontweight='bold',color='white',bbox=dict(facecolor='#252525',alpha=.75,pad=2,edgecolor='none'))
 a.axis('off')
 a=fig.add_subplot(g[1,j]);fg,_=M.central_foreground(tight);fl,masks,ch=v2._exclusive_colour_masks(tight,fg);top=sorted(masks,key=lambda q:(-int(masks[q].sum()),q))[0];sel=masks['redmagenta'] if top=='redmagenta' else fl
 rgb=cv2.cvtColor(tight,cv2.COLOR_BGR2RGB);gray=cv2.cvtColor(tight,cv2.COLOR_BGR2GRAY);display=np.repeat(gray[:,:,None],3,axis=2).astype(float)*.22+238*.78;display[sel]=rgb[sel]
 a.imshow(display.astype(np.uint8));a.axis('off');a.text(.5,-.08,f"C* = {r['chroma']:.1f}",ha='center',va='top',fontsize=10,transform=a.transAxes)
 a=fig.add_subplot(g[2,j]);height,width=fg.shape;k=max(3,int(round(min(height,width)*.055))|1);kernel=cv2.getStructuringElement(cv2.MORPH_ELLIPSE,(k,k));body=M.largest_central_component(cv2.morphologyEx(cv2.morphologyEx(fg,cv2.MORPH_OPEN,kernel),cv2.MORPH_CLOSE,kernel));rot,_=M.rotate_mask_to_major_axis(body);ys,xs=np.nonzero(rot);s=rot[ys.min():ys.max()+1,xs.min():xs.max()+1];h,w=s.shape;assert abs(h/w-r['shape_original'])<1e-8
 a.imshow(s,cmap=matplotlib.colors.ListedColormap(['#ffffff','#465761']),vmin=0,vmax=1);a.add_patch(Rectangle((-.5,-.5),w,h,fill=False,lw=1.2,linestyle='--',edgecolor='#657d83'));a.set_xlim(-w*.11,w*1.11);a.set_ylim(h*1.11,-h*.11);a.axis('off');a.text(.5,-.06,f"H/W = {r['ratio']:.2f}",ha='center',va='top',fontsize=10,transform=a.transAxes)
for i,(txt,desc) in enumerate([('Angle','Image vertical'),('Chroma','Selected pixels'),('Aspect ratio','Aligned mask')]):
 a=fig.axes[base_axes+i] # first column axes
 p=a.get_position();fig.text(.025,(p.y0+p.y1)/2+.015,txt,fontsize=10,fontweight='bold',va='center');fig.text(.025,(p.y0+p.y1)/2-.024,desc,fontsize=8,color='#555555',va='center')
fig.savefig(D/'Fig1.png',dpi=320,facecolor='white');fig.savefig(D/'Fig1.pdf',dpi=320,facecolor='white')

# High-quality, print-resolution compressed raster for the Word manuscript only.
Image.open(D/'Fig1.png').convert('RGB').save(D/'Fig1_embedded.jpg',quality=96,subsampling=0,dpi=(320,320))
