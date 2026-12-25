"""Illustrate frozen v2 trait extraction on licensed manually localized photos."""
import json, math, hashlib
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
import numpy as np, cv2
from measure_examples import D,M,v2,analyze,BOXES
from pathlib import Path
ids=[715873792,662625154,42964239,698838342]
labels=['Upward','Sideways','Downward','Pale florets']
metadata={x['photo_id']:x for x in json.loads((D/'figure1_examples.json').read_text())}
fig=plt.figure(figsize=(8.2,5.8),facecolor='white')
g=fig.add_gridspec(3,4,left=.155,right=.985,top=.90,bottom=.075,wspace=.08,hspace=.34,height_ratios=[1.35,1,1])
meta=[]
for j,(id,title) in enumerate(zip(ids,labels)):
 r,(im,tight,ctx)=analyze(id,BOXES[id])
 assert all(r[k]=='usable' for k in ['orientation_status','colour_status','shape_status'])
 m=metadata[id];assert m['sha256']==hashlib.sha256((D/'large'/f'{id}.jpg').read_bytes()).hexdigest();m['measurement']=r;meta.append(m)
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
for i,(txt,desc) in enumerate([('a  Angle','Image vertical'),('b  Chroma','Selected pixels'),('c  Outline','Aligned mask')]):
 a=fig.axes[i] if False else fig.axes[i] # first column axes
 p=a.get_position();fig.text(.025,(p.y0+p.y1)/2+.015,txt,fontsize=10,fontweight='bold',va='center');fig.text(.025,(p.y0+p.y1)/2-.024,desc,fontsize=8,color='#555555',va='center')
fig.savefig(D/'Fig1.png',dpi=320,facecolor='white');fig.savefig(D/'Fig1.pdf',dpi=320,facecolor='white')
(D/'figure1_examples.json').write_text(json.dumps(meta,ensure_ascii=False,indent=2))
