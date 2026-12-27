"""Independent-photo diagnostic with pre-prediction coarse crown annotations.
No tuning on these annotations. Boxes are manual, not detector evaluation.
Crown envelope inclusion and rough image-plane axis, not pixel ground truth.
"""
import argparse,json,math,hashlib,io,sys
from pathlib import Path
import requests,cv2,numpy as np,matplotlib.pyplot as plt
from PIL import Image,ImageOps
from grabcut_trait_pilot import crop,segment,V,measures
from corolla_anatomy_v2 import estimate
from hybrid_trait_candidate import choose
cv2.setNumThreads(1)
P=argparse.ArgumentParser();P.add_argument('manifest',type=Path);P.add_argument('--cache',type=Path,default=Path('work/independent-cache'));P.add_argument('--out',type=Path,default=Path('work/independent-results'));a=P.parse_args()
a.cache.mkdir(parents=True,exist_ok=True);a.out.mkdir(parents=True,exist_ok=True)
M=json.loads(a.manifest.read_text())
rows=[];fig,axs=plt.subplots(len(M),4,figsize=(10,2.25*len(M)),squeeze=False)
def med(x):return float(np.median(x)) if len(x) else None
def finite(v):return float(v) if np.isfinite(v) else None
for j,r in enumerate(M):
    pid=r['photo_id'];path=a.cache/f'{pid}.jpg'
    if not path.exists():
        z=requests.get(r['url'],timeout=(10,40));z.raise_for_status();path.write_bytes(z.content)
    data=path.read_bytes();assert hashlib.sha256(data).hexdigest()==r['sha256'],pid
    im=ImageOps.exif_transpose(Image.open(io.BytesIO(data))).convert('RGB');w,h=im.size
    b=[int(v*d) for v,d in zip(r['bbox_normalized'],[w,h,w,h])]
    cr,bb=crop(im,b);rgb=np.array(cr);bgr=cv2.cvtColor(rgb,cv2.COLOR_RGB2BGR)
    H,W=rgb.shape[:2]
    poly=(np.array(r['poly'])*[W,H]).astype(np.int32)
    ref=np.zeros((H,W),np.uint8);cv2.fillPoly(ref,[poly],1);ref=ref.astype(bool)
    lab=cv2.cvtColor(bgr,cv2.COLOR_BGR2LAB).astype(float);ch=np.hypot(lab[:,:,1]-128,lab[:,:,2]-128)
    # Erode manual envelope to avoid uncertain peripheral pixels / gaps.
    radius=max(1,round(min(H,W)*.04));ker=cv2.getStructuringElement(cv2.MORPH_ELLIPSE,(2*radius+1,2*radius+1));core=cv2.erode(ref.astype('uint8'),ker).astype(bool)
    ref_chroma=med(ch[core])
    refangle=None
    if r['base'] is not None:
        v=(np.array(r['tip'])-r['base'])*[W,H];refangle=math.degrees(math.acos(np.clip(-v[1]/np.linalg.norm(v),-1,1)))
    old,_=V.MEASURE.central_foreground(bgr);om=measures(bgr,old.astype(bool));g,route=segment(cr,bb);gm=measures(bgr,g);n=estimate(bgr,g)
    row=dict(photo_id=pid,taxon=r['taxon'],group=r['group'],reference_chroma=ref_chroma,reference_angle=refangle,crop_size=[W,H],route=route)
    masks=[om['selected'],gm['selected'],n['crown'] if n else np.zeros_like(g)]
    for name,m,z in zip(['legacy','grabcut_old','anatomy'],masks,[om,gm,n]):
        val=finite(z['chroma']) if z else None;angle=finite(z['angle']) if z else None
        row[name]=dict(chroma=val,angle=angle,chroma_error=None if val is None else abs(val-ref_chroma),angle_error=None if angle is None or refangle is None else abs(angle-refangle),inside_envelope=float((m&ref).sum()/m.sum()) if m.any() else None,conditional_envelope_retention=float((m&ref&g).sum()/(ref&g).sum()) if (ref&g).any() else None,confidence=None if name!='anatomy' or n is None else n['confident'])
    h=choose(om,n);ha=finite(h['angle']);row['hybrid_angle_candidate']=dict(angle=ha,angle_error=None if ha is None or refangle is None else abs(ha-refangle),route=h['angle_route'])
    if n:row['anatomy_diagnostics']={key:n[key] for key in ['split_score','sign_cue','anisotropy','cut','confident']}
    rows.append(row)
    for k,(ax,mask) in enumerate(zip(axs[j],[None,*masks])):
        ax.axis('off')
        if j==0:ax.set_title(['Raw reference','Legacy','GrabCut + legacy','Anatomical v2'][k])
        if mask is None:
            ax.imshow(rgb);ax.plot(*np.vstack([poly,poly[0]]).T,color='cyan',lw=1)
            if r['base'] is not None:ax.annotate('',xy=np.array(r['tip'])*[W,H],xytext=np.array(r['base'])*[W,H],arrowprops=dict(arrowstyle='->',color='white',lw=1.2))
            label=f"{r['index']} {r['taxon'].replace('Cirsium ','')} | C* {ref_chroma:.1f} | {refangle:.0f}°" if refangle is not None else f"{r['index']} frontal | C* {ref_chroma:.1f}"
        else:
            gray=cv2.cvtColor(rgb,cv2.COLOR_RGB2GRAY);vis=np.repeat((gray*.2+255*.8).astype('uint8')[:,:,None],3,axis=2);vis[mask]=rgb[mask];ax.imshow(vis)
            z=row[['legacy','grabcut_old','anatomy'][k-1]]
            c=z['chroma'];a0=z['angle'];label=f"C* {c:.1f}" if c is not None else 'abstain';label+=f" | {a0:.0f}°" if a0 is not None else ' | —'
        ax.text(.5,-.02,label,transform=ax.transAxes,ha='center',va='top',fontsize=8)
    print(r['index'],row,flush=True)
fig.tight_layout(h_pad=1.1);fig.savefig(a.out/'comparison.jpg',dpi=120);plt.close(fig)
(a.out/'results.json').write_text(json.dumps(rows,indent=2,allow_nan=False))
def summary(rr):
    o={'n':len(rr)}
    for k in ['chroma_error','angle_error','inside_envelope','conditional_envelope_retention']:
        common=[r for r in rr if all(r[m][k] is not None for m in ['legacy','grabcut_old','anatomy'])]
        o[k]={'common_n':len(common)}
        for m in ['legacy','grabcut_old','anatomy']:
            v=[r[m][k] for r in rr if r[m][k] is not None]
            o[k][m]=dict(n=len(v),median=med(v),common_median=med([r[m][k] for r in common]),common_mean=float(np.mean([r[m][k] for r in common])) if common else None)
    return o
s={g:summary([r for r in rows if g=='all' or r['group']==g]) for g in ['all','pale','pigmented']}
h=[r['hybrid_angle_candidate']['angle_error'] for r in rows if r['hybrid_angle_candidate']['angle_error'] is not None];s['posthoc_hybrid_angle']={'n':len(h),'median':med(h),'mean':float(np.mean(h)) if h else None,'fallback_n':sum(r['hybrid_angle_candidate']['route']=='anatomical_fallback_candidate' and r['reference_angle'] is not None for r in rows),'fallback_errors':[r['hybrid_angle_candidate']['angle_error'] for r in rows if r['hybrid_angle_candidate']['route']=='anatomical_fallback_candidate' and r['reference_angle'] is not None]}
(a.out/'summary.json').write_text(json.dumps(s,indent=2,allow_nan=False));print(json.dumps(s,indent=2))
