"""Illustration for the outline-only reanalysis. No ecological data refit."""
import sys,io,math,json,hashlib,os
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import requests,cv2,numpy as np
from PIL import Image,ImageOps
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle,Polygon
D=Path(__file__).resolve().parent
ROOT=D.parents[2]
sys.path.insert(0,str(ROOT/'analysis/outline_ecology'))
from grabcut_trait_pilot import V,segment,crop,projected
cv2.setNumThreads(1)
CACHE=Path(os.environ.get('FIG1_CACHE',str(ROOT/'work/outline_fig1_cache')))
CACHE.mkdir(parents=True,exist_ok=True)
TEAL='#007D80'; ORANGE='#E5A54C'; NAVY='#243946'
def fetch(row):
    pid=row['photo_id']; p=CACHE/f'{pid}.jpg'
    wanted=row.get('sha256')
    urls=[row['url']]
    if wanted:
        urls+=[row['url'].rsplit('/',1)[0]+'/large.jpg',row['url'].rsplit('/',1)[0]+'/large.jpeg']
    if not p.exists() or (wanted and hashlib.sha256(p.read_bytes()).hexdigest()!=wanted):
        for url in dict.fromkeys(urls):
            try:
                r=requests.get(url,timeout=(10,45));r.raise_for_status()
                if wanted and hashlib.sha256(r.content).hexdigest()!=wanted:continue
                p.write_bytes(r.content);break
            except requests.RequestException:continue
        else:raise RuntimeError(f'No verified licensed photo {pid}')
    data=p.read_bytes()
    if wanted:assert hashlib.sha256(data).hexdigest()==wanted
    im=Image.open(io.BytesIO(data))
    return ImageOps.exif_transpose(im).convert('RGB'),hashlib.sha256(data).hexdigest()
def padded(im,b,p):
    x,y,X,Y=b;dx=X-x;dy=Y-y;w,h=im.size
    return im.crop((max(0,int(x-p*dx)),max(0,int(y-p*dy)),min(w,int(X+p*dx)),min(h,int(Y+p*dy))))
def selected(bgr):
    fg,_=V.MEASURE.central_foreground(bgr)
    fl,ms,_=V._exclusive_colour_masks(bgr,fg)
    top=sorted(ms,key=lambda k:(-int(ms[k].sum()),k))[0]
    return ms['redmagenta'] if top=='redmagenta' else fl
def arrow(head,context):
    scale=min(1.,320/max(context.shape[:2]))
    h=cv2.resize(head,None,fx=scale,fy=scale,interpolation=cv2.INTER_AREA) if scale<1 else head
    fg,_=V.MEASURE.central_foreground(h)
    y,x=np.nonzero(fg); fl,_,_=V._exclusive_colour_masks(h,fg);fy,fx=np.nonzero(fl)
    center,eig,_=cv2.PCACompute2(np.column_stack([x,y]).astype(np.float32),mean=None,maxComponents=2)
    c=center[0];v=eig[0].astype(float);v/=np.linalg.norm(v)
    v*=1 if np.median((np.column_stack([fx,fy])-c)@v)>=0 else -1
    sc=np.array([head.shape[1]/h.shape[1],head.shape[0]/h.shape[0]])
    return c*sc,v*sc*min(h.shape[:2])*.36,math.degrees(math.acos(np.clip(-v[1],-1,1)))
def measure(row):
    im,sha=fetch(row)
    if 'bbox_normalized' in row:b=[int(v*d) for v,d in zip(row['bbox_normalized'],[im.width,im.height]*2)]
    else:b=row['measurement']['bbox']
    head=np.asarray(padded(im,b,.12));ctx=np.asarray(padded(im,b,1.5))
    h=cv2.cvtColor(head,cv2.COLOR_RGB2BGR);c=cv2.cvtColor(ctx,cv2.COLOR_RGB2BGR)
    hf,cf=cv2.flip(h,1),cv2.flip(c,1)
    col=[V.colour_measurement_v2(z) for z in (h,hf)]
    ori=[V.orientation_measurement_v2(h,c),V.orientation_measurement_v2(hf,cf)]
    cs,cc=V.MEASURE.status_colour(*col,.55)
    os,oc=V.MEASURE.status_orientation(*ori,.65,20)
    chroma=V.MEASURE.finite_mean(*[z.get('median_lab_chroma') for z in col])
    angle=V.MEASURE.finite_mean(*[z.get('angle_degrees') for z in ori])
    sel=selected(h);sel_flip=selected(hf)
    cr,bb=crop(im,b);mask,route=segment(cr,bb);ratio=projected(mask)
    ax=arrow(h,c) if os=='usable' else None
    if ax: assert abs(ax[2]-ori[0]['angle_degrees'])<.05
    return dict(row=row,sha=sha,b=b,im=im,head=head,ctx=ctx,cr=np.asarray(cr),mask=mask,ratio=ratio,route=route,sel=sel,sel_flip=sel_flip,
                chroma=chroma,angle=angle,cs=cs,cc=cc,os=os,oc=oc,ax=ax,
                chroma_original=col[0].get('median_lab_chroma'),chroma_reflected=col[1].get('median_lab_chroma'),angle_original=ori[0].get('angle_degrees'),angle_reflected=ori[1].get('angle_degrees'))
def masked(rgb,mask):
    vis=np.empty_like(rgb);vis[:]=[39,45,49];vis[mask]=rgb[mask];return vis
def outline(ax,z):
    rgb=z['cr'];m=z['mask'];ax.imshow(masked(rgb,m))
    ax.contour(m.astype(float),levels=[.5],colors=['#5CE3D8'],linewidths=.7)
    y,x=np.where(m);p=np.column_stack([x,y]).astype(float);ctr=p.mean(0)
    _,v=np.linalg.eigh(np.cov(p.T));v=v[:,::-1];q=(p-ctr)@v;lo=q.min(0);hi=q.max(0)
    corners=np.array([[lo[0],lo[1]],[hi[0],lo[1]],[hi[0],hi[1]],[lo[0],hi[1]]])@v.T+ctr
    ax.add_patch(Polygon(corners,closed=True,fill=False,ls='--',lw=.8,ec='white'))
    for j in range(2):
        a=ctr+lo[j]*v[:,j];b=ctr+hi[j]*v[:,j]
        ax.plot([a[0],b[0]],[a[1],b[1]],lw=1.7,color=ORANGE if j==0 else '#5CE3D8')
def strip(ax):
    ax.axis('off')
def title(ax,text):
    ax.set_title(text,fontsize=9,fontweight='medium',pad=5,color=NAVY)
def foot(ax,text):
    ax.text(.5,-.045,text,ha='center',va='top',transform=ax.transAxes,fontsize=9,color=NAVY)
def species(z):
    return 'C. '+z['row']['taxon'].split()[1]
def paint_orientation(ax,z):
    import matplotlib.patheffects as pe
    ax.imshow(z['head'])
    center,v,_=z['ax']
    # Dashed vertical and solid signed PCA axis originate at the same point.
    L=np.linalg.norm(v)
    for xy,ls,col in [(center+[0,-L],'--','white'),(center+v,'-','#FFD35D')]:
        a=ax.annotate('',xy=xy,xytext=center,arrowprops=dict(arrowstyle='-|>',lw=2.0,color=col,linestyle=ls,shrinkA=0,shrinkB=0))
        a.arrow_patch.set_path_effects([pe.Stroke(linewidth=3.8,foreground='#21323B'),pe.Normal()])
def scalar(x):
    return float(x) if x is not None and np.isfinite(x) else None
def prov(z,trait):
    r=z['row']
    d=dict(trait=trait,photo_id=r['photo_id'],taxon=r['taxon'],source_url=r['url'],license=r.get('license_url',r.get('license')),attribution=r['attribution'],sha256=z['sha'],manual_bbox=z['b'])
    if trait=='orientation':
        d.update(angle=scalar(z['angle']),original_angle=scalar(z['angle_original']),reflected_angle=scalar(z['angle_reflected']),status=z['os'],confidence=scalar(z['oc']))
    elif trait=='chroma':
        d.update(chroma=scalar(z['chroma']),original_chroma=scalar(z['chroma_original']),reflected_chroma=scalar(z['chroma_reflected']),status=z['cs'],confidence=scalar(z['cc']),original_selected_pixels=int(z['sel'].sum()),reflected_selected_pixels=int(z['sel_flip'].sum()))
    else:d.update(projected_ratio=scalar(z['ratio']),route=z['route'])
    return d
def figure():
    meta=json.loads((D/'examples.json').read_text())
    with ThreadPoolExecutor(max_workers=6) as pool:zs=list(pool.map(measure,meta['examples']))
    Z={z['row']['photo_id']:z for z in zs}
    poses=[715873792,662625154,314147098]
    cols=[295954464,141264914,662625154]
    shapes=[698838342,715873792,298009577]
    for i in poses:assert Z[i]['os']=='usable'
    for i in cols:assert Z[i]['cs']=='usable'
    for i in shapes:assert np.isfinite(Z[i]['ratio'])
    for i in poses:assert Z[i]['ax'] is not None
    assert np.all(np.diff([Z[i]['chroma'] for i in cols])>0)
    assert np.all(np.diff([Z[i]['ratio'] for i in shapes])>0)
    # Accessible palette; separate examples per trait; raw pixel colours retained.
    plt.rcParams.update({'font.family':'DejaVu Sans','font.size':9,'axes.titlesize':9,'pdf.fonttype':42,'ps.fonttype':42})
    f=plt.figure(figsize=(8.4,9.6),facecolor='white')
    gs=f.add_gridspec(4,1,left=.06,right=.975,top=.875,bottom=.075,height_ratios=[1.04,1.0,1.05,1.0],hspace=.55)
    f.text(.06,.979,'Photographic measurements of capitulum traits',fontsize=15,fontweight='bold',color=NAVY,va='top')
    f.text(.06,.951,'Outline-only reanalysis  •  Chroma and orientation retain v2 definitions',fontsize=9.5,color='#485962',va='top')
    # A: actual archived YOLO coordinates, not a manually constructed detector prediction.
    a=gs[0].subgridspec(1,3,width_ratios=[1,1,1.5],wspace=.27)
    prod=meta['production'];im,sha=fetch(prod);b=prod['bbox'];crop_im,bb=crop(im,b)
    ax=f.add_subplot(a[0,0]);strip(ax);ax.imshow(im)
    x,y,X,Y=b;ax.add_patch(Rectangle((x,y),X-x,Y-y,fill=False,ec='#FFD35D',lw=1.7))
    title(ax,'Archived YOLO detection')
    # Show surrounding context at enough scale to locate the detector box.
    ax=f.add_subplot(a[0,1]);strip(ax);ax.imshow(crop_im)
    x,y,X,Y=bb;ax.add_patch(Rectangle((x,y),X-x,Y-y,fill=False,ec='#FFD35D',lw=1.0,ls='--'))
    title(ax,'Padded head crop')
    ax=f.add_subplot(a[0,2]);strip(ax)
    for j,(lab,method,co) in enumerate([('Orientation (°)','v2 signed PCA + reflection','#374957'),('Chroma (C*)','v2 floral-pixel selection','#374957'),('Outline ratio','GrabCut + PCA-frame extents',TEAL)]):
        y=.91-j*.34
        ax.text(0,y,lab,transform=ax.transAxes,fontsize=10.5,fontweight='bold',color=co)
        ax.text(0,y-.145,method,transform=ax.transAxes,fontsize=9.2,color='#485962')
    f.text(.06,gs[0].get_position(f).y1+.030,'(a) Detector coordinates and trait-specific measurements',fontweight='bold',fontsize=11,color=NAVY)
    # B: direction. Real projected angles and legacy QC checks.
    bgs=gs[1].subgridspec(1,3,wspace=.20)
    f.text(.06,gs[1].get_position(f).y1+.025,'(b) Orientation — image-plane angle',fontsize=11,fontweight='bold',color=NAVY)
    f.text(.975,gs[1].get_position(f).y1+.020,'Dashed: image up   •   Solid: floral axis',fontsize=8.2,color='#485962',ha='right')
    for j,i in enumerate(poses):
        z=Z[i];ax=f.add_subplot(bgs[0,j]);strip(ax);paint_orientation(ax,z)
        title(ax,['Upward','Oblique / sideways','Downward'][j]);foot(ax,f"{z['angle']:.0f}°  |  {species(z)}")
    # C: faithful original-view selected pixels on dark neutral background.
    cgs=gs[2].subgridspec(1,3,wspace=.22)
    f.text(.06,gs[2].get_position(f).y1+.025,'(c) Chroma — median Lab C* of selected floral pixels',fontsize=11,fontweight='bold',color=NAVY)
    for j,i in enumerate(cols):
        z=Z[i];inner=cgs[0,j].subgridspec(1,2,wspace=.035)
        ar=f.add_subplot(inner[0]);am=f.add_subplot(inner[1]);strip(ar);strip(am)
        ar.imshow(z['head']);am.imshow(masked(z['head'],z['sel']));ar.set_anchor('N');am.set_anchor('N')
        title(ar,'Crop');title(am,'Selected pixels')
        pos=cgs[0,j].get_position(f);f.text((pos.x0+pos.x1)/2,pos.y0-.012,f"C* = {z['chroma']:.1f}  |  {species(z)}",ha='center',va='top',fontsize=8.5,color=NAVY)
    # D: two extents in PCA frame, not a segmentation of individual organs.
    dgs=gs[3].subgridspec(1,3,wspace=.22)
    f.text(.06,gs[3].get_position(f).y1+.025,'(d) Projected outline — GrabCut foreground',fontsize=11,fontweight='bold',color=TEAL)
    f.text(.975,gs[3].get_position(f).y1+.020,'Gold: PCA 1   •   Teal: PCA 2',fontsize=8.2,color='#485962',ha='right')
    for j,i in enumerate(shapes):
        z=Z[i];ax=f.add_subplot(dgs[0,j]);strip(ax);outline(ax,z)
        title(ax,['Broad','Intermediate','Elongate'][j]);foot(ax,f"Ratio = {z['ratio']:.2f}  |  {species(z)}")
    f.text(.06,.016,'Illustrative licensed photographs; (a) archived detector box, (b–d) manual localization. Angle and C* labels use\noriginal/reflected v2 means; overlays show the original view. Ratio = PCA 1 / PCA 2 extent, including pixel width.',fontsize=7.7,color='#485962',va='bottom')
    f.savefig(D/'Fig1_OutlineOnly.png',dpi=320)
    f.savefig(D/'Fig1_OutlineOnly.pdf',dpi=320)
    plt.close(f)
    receipt=dict(version='outline-only-frozen',methods={'orientation':'archived v2 definition, original and horizontal reflection with context and QC','chroma':'archived v2 exclusive floral-pixel selection, original and horizontal reflection with QC','outline':'canonical GrabCut projected PCA extent ratio, seeded rescue only when needed'},production={**prod,'source_sha256':sha},examples=[prov(Z[i],t) for t,ids in [('orientation',poses),('chroma',cols),('outline',shapes)] for i in ids],notice='Manual localized illustrations use recomputed v2/GrabCut methods; not the archived analysis rows or validation sample. Displayed masks are original views. No ecological analysis data changed.')
    (D/'Fig1_provenance.json').write_text(json.dumps(receipt,indent=2,ensure_ascii=False,allow_nan=False)+'\n')
if __name__=='__main__':figure()
