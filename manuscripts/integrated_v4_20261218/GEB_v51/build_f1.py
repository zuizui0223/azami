"""F1: archived YOLO example plus fixed illustrative high-resolution examples."""
import sys,io,json,hashlib,urllib.request,importlib.util,csv
from pathlib import Path
import cv2,numpy as np
from PIL import Image,ImageOps
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
REPO=Path(__file__).resolve().parents[3]
sys.path.insert(0,str(REPO/'analysis/axis_reanalysis'))
from adopted_outline import foreground,axes
work=Path(sys.argv[1]);out=Path(sys.argv[2]);out.mkdir(parents=True,exist_ok=True)
def module(p):
    s=importlib.util.spec_from_file_location('v2',p);m=importlib.util.module_from_spec(s);s.loader.exec_module(m);return m
v2=module(work/'code/56_run_primary_traits_continuous_v2.py');M=v2.MEASURE
def pad(b,p,w,h):
    x,y,X,Y=b;dx=(X-x)*p;dy=(Y-y)*p
    return max(0,int(x-dx)),max(0,int(y-dy)),min(w,int(X+dx)),min(h,int(Y+dy))
def cut(im,b):
    x,y,X,Y=b;return im.crop((x,y,X,Y))
def bgr(im):return cv2.cvtColor(np.asarray(im.convert('RGB')),cv2.COLOR_RGB2BGR)
def rgb(im):return cv2.cvtColor(im,cv2.COLOR_BGR2RGB)
def jpeg(im):
    buf=io.BytesIO();im.save(buf,'JPEG');return Image.open(io.BytesIO(buf.getvalue())).convert('RGB')
def mean(a,b,k):return M.finite_mean(a.get(k),b.get(k))
def selected(im):
    fg,_=M.central_foreground(im);floral, masks,_=v2._exclusive_colour_masks(im,fg)
    top=sorted(masks,key=lambda k:(-masks[k].sum(),k))[0]
    return masks['redmagenta'] if top=='redmagenta' else floral
def axis(im,ctx):
    s=min(1.,320/max(ctx.shape[:2]));q=cv2.resize(im,None,fx=s,fy=s,interpolation=cv2.INTER_AREA) if s<1 else im
    fg,_=M.central_foreground(q);yy,xx=np.nonzero(fg)
    ctr,vec,ev=cv2.PCACompute2(np.column_stack([xx,yy]).astype(np.float32),mean=None,maxComponents=2)
    c=ctr[0].astype(float);v=vec[0].astype(float);v/=max(np.linalg.norm(v),1e-9)
    fl,_,_=v2._exclusive_colour_masks(q,fg);y,x=np.nonzero(fl)
    if not len(x):return None
    if np.median((np.column_stack([x,y])-c)@v)<0:v=-v
    angle=float(np.degrees(np.arccos(np.clip(-v[1],-1,1))))
    return c/s,v,angle
def source(ex):
    id=ex['photo_id'];expected=ex['sha256'];dest=work/f'{id}.jpg'
    urls=[ex['url']]+[f'https://inaturalist-open-data.s3.amazonaws.com/photos/{id}/large.{ext}' for ext in ('jpg','jpeg')]
    if dest.exists() and hashlib.sha256(dest.read_bytes()).hexdigest()==expected:return dest
    for url in dict.fromkeys(urls):
        try:
            with urllib.request.urlopen(urllib.request.Request(url,headers={'User-Agent':'Cirsium figure reproducibility/1.0'}),timeout=35) as f: data=f.read()
            if hashlib.sha256(data).hexdigest()==expected:dest.write_bytes(data);return dest
        except Exception:pass
    raise RuntimeError(f'Could not recover hash-verified example {id}')
def prep(im,box,archive=False):
    w,h=im.size;bb=pad(box,.12,w,h);cc=pad(box,1.5,w,h)
    tight=cut(im,bb);ctx=cut(im,cc)
    if archive: tight=jpeg(tight);ctx=jpeg(ctx)
    a=bgr(tight);c=bgr(ctx);flip=cv2.flip(a,1);cf=cv2.flip(c,1)
    aa=v2.orientation_measurement_v2(a,c);ab=v2.orientation_measurement_v2(flip,cf)
    ca=v2.colour_measurement_v2(a);cb=v2.colour_measurement_v2(flip)
    os=M.status_orientation(aa,ab,.65,20);cs=M.status_colour(ca,cb,.55)
    ar=axis(a,c);print('REPLAY angle',archive,ar[2] if ar else None,aa.get('angle_degrees'),flush=True)
    assert ar is not None and abs(ar[2]-aa['angle_degrees'])<.02
    col=selected(a);assert col.any()
    # Reconstruct the actual original-view JPEG crop used in the outline replay.
    o=a if archive else bgr(jpeg(tight));mask=foreground(M,o);geom=axes(mask)
    assert geom is not None
    return dict(tight=tight,bb=bb,angle=mean(aa,ab,'angle_degrees'),chroma=mean(ca,cb,'median_lab_chroma'),angle_status=os[0],chroma_status=cs[0],axis=ar,selected=col,outline=o,mask=mask,geom=geom,ratio=float(geom[-1][0]/geom[-1][1]))
def show(ax,img):
    ax.imshow(img,interpolation='nearest');ax.set_axis_off()
def orient(ax,r):
    a=np.asarray(r['tight']);show(ax,a)
    c,v,angle=r['axis'];L=min(a.shape[:2])*.36
    ax.annotate('',xy=c+v*L,xytext=c-v*L*.55,arrowprops={'arrowstyle':'-|>','color':'#72F0FF','lw':1.8})
    hh,ww=a.shape[:2]; x=.1*ww; y=.72*hh
    ax.annotate('',xy=(x,y-.39*hh),xytext=(x,y),arrowprops={'arrowstyle':'-|>','color':'white','lw':1.45})
def colour(ax,r):
    a=np.asarray(r['tight']).copy();m=r['selected']
    bg=(np.mean(a,2)*.21).astype(np.uint8);q=np.repeat(bg[:,:,None],3,axis=2);q[m]=a[m]
    show(ax,q)
def outline(ax,r):
    a=rgb(r['outline']);show(ax,a);m=r['mask']
    # Tint actual retained foreground and draw direct projected span rectangle.
    z=np.zeros((*m.shape,4));z[m]=[.16,.72,.68,.32];ax.imshow(z)
    ax.contour(m,levels=[.5],colors=['#D7FFFF'],linewidths=.65)
    c,b,lo,hi,ex=r['geom'];q=np.array([[lo[0],lo[1]],[hi[0],lo[1]],[hi[0],hi[1]],[lo[0],hi[1]],[lo[0],lo[1]]])
    xy=q@b.T+c;ax.plot(*xy.T,color='white',ls='--',lw=.8)
    for k,ch,cl in ((0,'L','#73E6FF'),(1,'W','#FFDD77')):
        q=np.zeros((2,2));q[:,k]=[lo[k],hi[k]];q[:,1-k]=(lo[1-k]+hi[1-k])/2
        p=q@b.T+c
        ax.annotate('',xy=p[1],xytext=p[0],arrowprops={'arrowstyle':'<->','color':cl,'lw':1.25})
        mid=p[0]*.27+p[1]*.73
        ax.text(*mid,ch,color=cl,ha='center',va='center',fontsize=7,weight='bold',bbox={'facecolor':'#19323B','alpha':.8,'pad':.3,'edgecolor':'none'})
def receipt(r):
    return {k:r[k] for k in ('bb','angle','chroma','angle_status','chroma_status','ratio')}|{'chroma_pixels_original':int(r['selected'].sum()),'foreground_pixels':int(r['mask'].sum()),'axis_original_angle':r['axis'][2],'span_L_W_px':r['geom'][-1].tolist()}
meta=list(csv.DictReader((REPO/'legacy/v3/reproducibility/figures/source/Figure_1_real_photo_measurement_provenance.csv').open()))[0]
assert meta['photo_id']=='532420148'
p=work/'532420148.jpg';assert hashlib.sha256(p.read_bytes()).hexdigest()=='db9683a4cabe88161470ae60860745e1c6cd18bade0e10a344e7bdb7974cdeb2'
# The archived v49 JPEG is large (768x1024); detector coordinates are on the
# original medium image. Download the exact documented variant rather than
# applying medium coordinates to large pixels or resizing the display JPEG.
with urllib.request.urlopen(urllib.request.Request(meta['medium_image_url'],headers={'User-Agent':'Cirsium figure reproducibility/1.0'}),timeout=60) as f: medium=f.read()
im=Image.open(io.BytesIO(medium)).convert('RGB')
assert im.size==(375,500),im.size
box=[float(meta['bbox_'+s]) for s in ('x1','y1','x2','y2')]
r=prep(im,box,True)
# Baseline head angle/chroma from archived eligibility and aggregation, not altered.
ar=float(meta['orientation_angle_degrees']);ch=float(meta['corolla_lab_chroma'])
examples=json.loads((Path(__file__).with_name('F1_sources.json')).read_text())
result=[]
for ex in examples:
    path=source(ex)
    orig=Image.open(path);ori=ImageOps.exif_transpose(orig).convert('RGB')
    z=prep(ori,ex['measurement']['bbox'])
    assert z['angle_status']==z['chroma_status']=='usable'
    assert z['selected'].dtype==bool
    assert np.isfinite([z['chroma'],z['angle'],z['ratio']]).all()
    result.append((ex,z))
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':8.5,'pdf.fonttype':42,'savefig.facecolor':'white'})
f=plt.figure(figsize=(168/25.4,7.35))
f.text(.035,.98,'a  From field photograph to continuous traits',weight='bold',fontsize=10)
f.text(.035,.948,'Archived YOLO detection • reconstructed measurement crop',fontsize=8,color='#385563')
xs=np.linspace(.035,.805,5);width=.16
def topax(i):return f.add_axes([xs[i],.735,width,.16])
a=topax(0);show(a,im);x,y,X,Y=box;a.add_patch(Rectangle((x,y),X-x,Y-y,fill=False,ec='#FFDD77',lw=1.5))
a=topax(1);show(a,r['tight']);orient(topax(2),r);colour(topax(3),r);outline(topax(4),r)
for i,txt in enumerate(['YOLO box','12% crop','Head angle','Floral chroma','Outline ratio']):
    f.text(xs[i]+width/2,.917,txt,ha='center',weight='bold',fontsize=8)
for i,txt in enumerate(['confidence '+f"{float(meta['yolo_conf']):.2f}",f"{r['tight'].width} × {r['tight'].height} px",f'{r["angle"]:.1f}°',f'C* = {r["chroma"]:.1f}',f'L/W = {r["ratio"]:.2f}']):
    f.text(xs[i]+width/2,.719,txt,ha='center',color='#284957',weight='bold',fontsize=7.8)
f.text(.035,.690,'C. pannonicum',style='italic',fontsize=8)
f.text(.235,.690,'Angle and chroma from paired views • outline from original crop',fontsize=7.4,color='#385563')
f.text(.035,.648,'b  How the three traits vary among flower heads',weight='bold',fontsize=10)
f.text(.035,.623,'Manually located heads • original colour marks pixels used for C*',fontsize=8,color='#385563')
width=.241
xs=np.linspace(.202,.965-width,len(result))
for y,label,sub in [(.501,'Orientation','Head axis'),(.308,'Chroma','Selected pixels'),(.115,'Outline','Length / width')]:
    f.text(.035,y+.008,label,weight='bold',fontsize=8.6)
    f.text(.035,y-.014,sub,fontsize=7.4,color='#385563')
for i,(ex,z) in enumerate(result):
    x=xs[i]
    tax=ex['taxon'].replace('Cirsium ','C. ')
    f.text(x+width/2,.591,tax,ha='center',style='italic',fontsize=8.3)
    for y,func in [(.426,orient),(.233,colour),(.040,outline)]:
        ax=f.add_axes([x,y,width,.151]);func(ax,z)
    for y,txt in [(.405,f'{z["angle"]:.1f}°'),(.212,f'C* = {z["chroma"]:.1f}'),(.019,f'L/W = {z["ratio"]:.2f}')]:
        f.text(x+width/2,y,txt,ha='center',weight='bold',color='#284957',fontsize=8)
# Display every selected pixel, with no manual mask edits.
f.savefig(out/'Fig1.pdf');f.savefig(out/'Fig1.png',dpi=360);plt.close(f)
rec={'production_example':{'photo_id':int(meta['photo_id']),'taxon':meta['taxon_name'],'bbox':box,'archive_angle':ar,'archive_chroma':ch,'large_archive_sha256':hashlib.sha256(p.read_bytes()).hexdigest(),'medium_sha256':hashlib.sha256(medium).hexdigest(),'medium_dimensions':im.size,'recomputed_original_view':receipt(r)},'illustrations':[{'photo_id':e['photo_id'],'taxon':e['taxon'],'source_sha256':e['sha256'],'attribution':e['attribution'],'photo_page':e['photo_page'],'measurement':receipt(z)} for e,z in result]}
(out/'F1_receipt.json').write_text(json.dumps(rec,indent=2,ensure_ascii=False)+'\n')
print('PASS F1',json.dumps(rec,ensure_ascii=False))
