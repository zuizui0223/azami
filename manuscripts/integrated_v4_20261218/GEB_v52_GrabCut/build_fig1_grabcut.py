"""Fig. 1 illustration: actual recorded detector geometry and adopted GrabCut output.
Angle and chroma remain the frozen v2 measurements; candidate recalculations are separate."""
import sys,hashlib,io,json,csv,math
from pathlib import Path
import requests,cv2,numpy as np
from PIL import Image,ImageOps
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle,Polygon
D=Path(__file__).resolve().parent
ROOT=D.parents[2]
sys.path.insert(0,str(ROOT/'analysis/outline_ecology'))
from grabcut_trait_pilot import V,segment,measures,crop,projected
from matplotlib.lines import Line2D
cv2.setNumThreads(1)
C='#087F83';OR='#B65A37'
def fetch(url,sha=None):
    r=requests.get(url,timeout=(10,60));r.raise_for_status();b=r.content
    if sha and hashlib.sha256(b).hexdigest()!=sha:raise ValueError("photo hash mismatch")
    im=Image.open(io.BytesIO(b)).convert('RGB');im.load()
    return im
def source_example(m):
    u=m['url'];urls=[u,u.rsplit('/',1)[0]+'/large.jpg',u.rsplit('/',1)[0]+'/large.jpeg']
    for url in dict.fromkeys(urls):
        try:return ImageOps.exif_transpose(fetch(url,m['sha256']))
        except Exception:pass
    raise RuntimeError("No byte-identical licensed source for "+str(m['photo_id']))
def overlay(ax,im,mask,axes=False):
    rgb=np.asarray(im).copy();gray=cv2.cvtColor(rgb,cv2.COLOR_RGB2GRAY)
    vis=np.repeat((gray*.25+255*.75).astype('uint8')[:,:,None],3,axis=2)
    vis[mask]=rgb[mask];ax.imshow(vis)
    if mask.any():ax.contour(mask.astype(float),levels=[.5],colors=[C],linewidths=1.15)
    if axes and np.isfinite(projected(mask)):
        y,x=np.where(mask);p=np.column_stack([x,y]).astype(float);ctr=p.mean(0)
        _,v=np.linalg.eigh(np.cov(p.T));v=v[:,::-1];q=(p-ctr)@v;lo=q.min(0);hi=q.max(0)
        corners=np.array([[lo[0],lo[1]],[hi[0],lo[1]],[hi[0],hi[1]],[lo[0],hi[1]]])@v.T+ctr
        ax.add_patch(Polygon(corners,closed=True,fill=False,ls='--',lw=1.2,ec=C))
        for j in range(2):
            a=ctr+lo[j]*v[:,j];b=ctr+hi[j]*v[:,j]
            ax.plot([a[0],b[0]],[a[1],b[1]],lw=1.6,color=OR if j==0 else C)
def strip(ax):
    ax.set_xticks([]);ax.set_yticks([])
    for sp in ax.spines.values():sp.set_visible(False)
def figure():
    fig=plt.figure(figsize=(8.4,7.3),facecolor='white')
    gs=fig.add_gridspec(2,1,left=.045,right=.985,top=.94,bottom=.07,height_ratios=[1,2.05],hspace=.27)
    top=gs[0].subgridspec(1,5,wspace=.22,width_ratios=[1,1,1,1,1.15])
    meta=json.loads((D/'figure1_examples.json').read_text())
    archive=ROOT/'legacy/v3/reproducibility/figures/source/Figure_1_real_photo_measurement_provenance.csv'
    raw=None
    for r in csv.DictReader(archive.open()):
        try:
            im=fetch(r['medium_image_url']);b=[float(r['bbox_'+k]) for k in ['x1','y1','x2','y2']]
            cr,bb=crop(im,b);mask,route=segment(cr,bb);ratio=projected(mask)
            if np.isfinite(ratio):raw=im;break
        except Exception:continue
    if raw is None:raise RuntimeError("No archived detector example could be measured")
    production=dict(photo_id=r['photo_id'],bbox=b,taxon=r['taxon_name'],attribution=r['photo_attribution'],license=r['photo_license_code'],route=route,ratio=ratio,angle=float(r['orientation_angle_degrees']),chroma=float(r['corolla_lab_chroma']),image_url=r['medium_image_url'])
    axs=[fig.add_subplot(top[0,j]) for j in range(5)]
    for a in axs:strip(a)
    axs[0].imshow(raw);axs[0].set_title('Field photo',fontsize=9)
    axs[1].imshow(raw);x,y,X,Y=b;axs[1].add_patch(Rectangle((x,y),X-x,Y-y,fill=False,ec='#FFCE44',lw=2));axs[1].set_title('YOLO detection',fontsize=9)
    axs[2].imshow(cr);axs[2].set_title('Head crop',fontsize=9)
    overlay(axs[3],cr,mask,True);axs[3].set_title('GrabCut outline',fontsize=9)
    axs[4].axis('off');axs[4].set_title('Numerical traits',fontsize=9)
    for k,(lab,val) in enumerate([('Angle',f"{float(r['orientation_angle_degrees']):.1f}°"),('Chroma',f"{float(r['corolla_lab_chroma']):.1f} C*"),('Projected ratio',f'{ratio:.2f}')]):
        yy=.83-k*.30;axs[4].text(.02,yy,lab,fontsize=9,color='#444',transform=axs[4].transAxes)
        axs[4].text(.02,yy-.12,val,fontsize=13,fontweight='bold',color=C if k==2 else '#303030',transform=axs[4].transAxes)
    for a in axs[:4]:a.text(1.10,.5,'›',ha='center',va='center',transform=a.transAxes,fontsize=18,color='#555')
    fig.text(.045,.97,'(a) From field photograph to numerical phenotypes',fontsize=11,fontweight='bold')
    fig.text(.045,.663,'(b) Contrasting heads and extracted traits',fontsize=11,fontweight='bold')
    bot=gs[1].subgridspec(3,4,wspace=.16,hspace=.36,height_ratios=[1.05,1,1.05])
    names=['Upward','Sideways','Downward','Pale florets']
    records=[]
    for j,(m,title) in enumerate(zip(meta,names)):
        im=source_example(m);b=m['measurement']['bbox'];cr,bb=crop(im,b);mask,route=segment(cr,bb)
        ratio=projected(mask);rgb=np.array(cr);bgr=cv2.cvtColor(rgb,cv2.COLOR_RGB2BGR)
        old,quality=V.MEASURE.central_foreground(bgr);o=measures(bgr,old.astype(bool));n=measures(bgr,mask)
        # Original v48 context-scaled axis and pixel selection, computed on the uncompressed crop.
        ox,oy,OX,OY=b;w,h=im.size;dx=OX-ox;dy=OY-oy
        def pad(p):return (max(0,int(ox-p*dx)),max(0,int(oy-p*dy)),min(w,int(OX+p*dx)),min(h,int(OY+p*dy)))
        legacy=np.asarray(im.crop(pad(.12)));legacy_bgr=cv2.cvtColor(legacy,cv2.COLOR_RGB2BGR)
        context=im.crop(pad(1.5));scale=min(1.,320/max(context.size))
        head=cv2.resize(legacy_bgr,None,fx=scale,fy=scale,interpolation=cv2.INTER_AREA) if scale<1 else legacy_bgr
        fg,_=V.MEASURE.central_foreground(head);ys,xs=np.nonzero(fg)
        center,eig,_=cv2.PCACompute2(np.column_stack([xs,ys]).astype(np.float32),mean=None,maxComponents=2)
        axis=eig[0].astype(float);axis/=np.linalg.norm(axis);fl,_,_=V._exclusive_colour_masks(head,fg);fy,fx=np.nonzero(fl);center=center[0]
        axis*=1 if np.median((np.column_stack([fx,fy])-center)@axis)>=0 else -1
        measured=math.degrees(math.acos(np.clip(-axis[1],-1,1)))
        assert abs(measured-m['measurement']['original_angle'])<.05
        a=fig.add_subplot(bot[0,j]);a.imshow(legacy);strip(a);a.set_title(title,fontsize=9.5,fontweight='bold')
        lh,lw=legacy.shape[:2];hh,hw=head.shape[:2];c=center*np.array([lw/hw,lh/hh]);v=axis*np.array([lw/hw,lh/hh])*min(hw,hh)*.35
        a.annotate('',xy=c+v,xytext=c-v*.35,arrowprops=dict(arrowstyle='-|>',lw=2,color='white'))
        a.annotate('',xy=c+[0,-np.linalg.norm(v)],xytext=c,arrowprops=dict(arrowstyle='->',lw=1,color='white',linestyle='--'))
        a.text(.5,-.10,f"Angle {m['measurement']['angle']:.0f}°",transform=a.transAxes,ha='center',va='top',fontsize=9)
        a=fig.add_subplot(bot[1,j]);strip(a)
        oldfg,_=V.MEASURE.central_foreground(legacy_bgr);fl,ms,ch=V._exclusive_colour_masks(legacy_bgr,oldfg)
        top=sorted(ms,key=lambda k:(-int(ms[k].sum()),k))[0];selected=ms['redmagenta'] if top=='redmagenta' else fl
        gray=cv2.cvtColor(legacy,cv2.COLOR_RGB2GRAY);vis=np.repeat((gray*.20+255*.8).astype('uint8')[:,:,None],3,axis=2);vis[selected]=legacy[selected]
        a.imshow(vis);a.text(.5,-.10,f"C* {m['measurement']['chroma']:.1f}",transform=a.transAxes,ha='center',va='top',fontsize=9)
        a=fig.add_subplot(bot[2,j]);strip(a);overlay(a,cr,mask,True);a.text(.5,-.10,f'Ratio {ratio:.2f}' if np.isfinite(ratio) else 'No usable outline',transform=a.transAxes,ha='center',va='top',fontsize=9,color=C,fontweight='bold')
        records.append(dict(photo_id=m['photo_id'],taxon=m['taxon'],source_sha256=m['sha256'],attribution=m['attribution'],license=m['license_url'],manual_bbox=b,legacy_angle=m['measurement']['angle'],legacy_chroma=m['measurement']['chroma'],grabcut_ratio=None if not np.isfinite(ratio) else ratio,route=route,candidate_angle=None if not np.isfinite(n['angle']) else n['angle'],candidate_chroma=None if not np.isfinite(n['chroma']) else n['chroma']))
    fig.text(.045,.018,'Angle & chroma: archived v2  •  Ratio: GrabCut PCA-frame extent  •  Head crops shown with manual localization in (b)',fontsize=8,color='#444')
    fig.savefig(D/'Fig1_GrabCut.png',dpi=320);fig.savefig(D/'Fig1_GrabCut.pdf',dpi=320)
    (D/'Fig1_GrabCut_provenance.json').write_text(json.dumps(dict(production=production,examples=records),indent=2,ensure_ascii=False))
if __name__=='__main__':figure()
