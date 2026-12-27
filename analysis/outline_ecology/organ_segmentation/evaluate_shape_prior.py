"""Coarse annotation pilot, held out by photo, plus leave-taxon-out.
All labels are manually localized envelopes, not exact pixel-level masks.
Uncertain border pixels excluded. No heldout photos used for training.
"""
import argparse,json,hashlib,io,os,sys,math
from pathlib import Path
import cv2,numpy as np,requests
from PIL import Image,ImageOps
import matplotlib;matplotlib.use('Agg')
import matplotlib.pyplot as plt
from sklearn.model_selection import StratifiedKFold,LeaveOneGroupOut
import joblib
from organ_segmenter import *
from organ_shape_prior import features_with_anatomy
ROOT=Path(__file__).resolve().parent.parent
# local development layout or repository's analysis/outline_ecology/organ_segmentation/
for p in [ROOT/'analysis/outline_ecology',ROOT]:sys.path.insert(0,str(p))
from grabcut_trait_pilot import crop,segment
from corolla_anatomy_v2 import estimate
cv2.setNumThreads(1)
ap=argparse.ArgumentParser();ap.add_argument('manifest',type=Path);ap.add_argument('--cache',type=Path,required=True);ap.add_argument('--out',type=Path,required=True);ap.add_argument('--skip-taxon',action='store_true');a=ap.parse_args();a.cache.mkdir(parents=True,exist_ok=True);a.out.mkdir(parents=True,exist_ok=True)
M=json.loads(a.manifest.read_text());data=[]
def poly_mask(poly,H,W):
    o=np.zeros((H,W),np.uint8)
    if poly is not None:cv2.fillPoly(o,[(np.array(poly)*[W,H]).astype(np.int32)],1)
    return o
rng=np.random.default_rng(20261227)
for r in M:
    p=a.cache/f"{r['photo_id']}.jpg"
    if not p.exists():
        q=requests.get(r['url'],timeout=(10,40));q.raise_for_status();p.write_bytes(q.content)
    raw=p.read_bytes();assert hashlib.sha256(raw).hexdigest()==r['sha256']
    im=ImageOps.exif_transpose(Image.open(io.BytesIO(raw))).convert('RGB');w,h=im.size
    cr,bb=crop(im,[int(v*d) for v,d in zip(r['bbox_normalized'],[w,h,w,h])])
    bgr=cv2.cvtColor(np.array(cr),cv2.COLOR_RGB2BGR);H,W=bgr.shape[:2];r0=max(1,round(min(H,W)*.045))
    ker=cv2.getStructuringElement(cv2.MORPH_ELLIPSE,(2*r0+1,2*r0+1))
    crown=poly_mask(r['poly'],H,W);base=poly_mask(r['involucre_poly'],H,W)
    union=crown|base
    # ignore uncertain edges, including overlap; do not assign covered overlap.
    label=np.full((H,W),255,np.uint8)
    label[cv2.dilate(union,ker)==0]=0
    label[(cv2.erode(crown,ker)>0)&(base==0)]=1
    label[(cv2.erode(base,ker)>0)&(crown==0)]=2
    g,route=segment(cr,bb);an=estimate(bgr,g)
    baseline=np.zeros((H,W),np.uint8);baseline[g]=2
    if an is not None:baseline[an['crown']]=1
    bw,gw=resize_work(bgr,g);fn=features(bw);fg=features(bw,gw);fp=features_with_anatomy(bgr,g,an)
    yw=cv2.resize(label,(bw.shape[1],bw.shape[0]),interpolation=cv2.INTER_NEAREST)
    ss=[]
    for k in range(3):
        ind=np.flatnonzero(yw.ravel()==k)
        if len(ind):ss.extend(rng.choice(ind,min(600,len(ind)),replace=False))
    ix=np.array(ss,dtype=int)
    data.append(dict(r=r,bgr=bgr,label=label,crown=crown,base=base,baseline=baseline,f0=fn,f1=fg,f2=fp,
                     train0=fn.reshape(-1,fn.shape[-1])[ix],train1=fg.reshape(-1,fg.shape[-1])[ix],train2=fp.reshape(-1,fp.shape[-1])[ix],y=yw.ravel()[ix]))
print('prepared',len(data),flush=True)
def metrics(pred,label):
    valid=label!=255
    cm=np.bincount(3*label[valid].astype(int)+pred[valid].astype(int),minlength=9).reshape(3,3)
    return cm.tolist()
def traits(pred,d):
    a=masks_and_traits(d['bgr'],pred);ref=d['r'];L=d['label'];ref_ch=None;ref_ang=None
    if (L==1).any():
        lab=cv2.cvtColor(d['bgr'],cv2.COLOR_BGR2LAB).astype(float);ref_ch=float(np.median(np.hypot(lab[:,:,1]-128,lab[:,:,2]-128)[L==1]))
    if ref['base'] is not None:
        v=(np.array(ref['tip'])-ref['base'])*[L.shape[1],L.shape[0]]
        ref_ang=math.degrees(math.acos(np.clip(-v[1]/np.linalg.norm(v),-1,1)))
    return dict(chroma=a['chroma'],angle=a['angle'],ratio=a['projected_ratio'],
                chroma_abs_error=None if ref_ch is None or a['chroma'] is None else abs(a['chroma']-ref_ch),
                angle_abs_error=None if ref_ang is None or a['angle'] is None else abs(a['angle']-ref_ang))
def run(splits,kind):
    rows=[];preds={}
    for fold,(tr,te) in enumerate(splits):
        for mode in [2]:
            model=train(np.concatenate([data[i]['train'+str(mode)] for i in tr]),np.concatenate([data[i]['y'] for i in tr]))
            assert set(model.classes_)=={0,1,2}
            for i in te:
                d=data[i];pred,probs=predict(model,d['f'+str(mode)],d['label'].shape)
                preds[(int(i),mode)]=pred;rows.append(dict(index=d['r']['index'],photo_id=d['r']['photo_id'],taxon=d['r']['taxon'],group=d['r']['group'],fold=fold,mode='RGB/context+GrabCut+anatomy',cm=metrics(pred,d['label']),**traits(pred,d)))
        print(kind,'fold',fold,'test',len(te),flush=True)
    for i,d in enumerate(data):rows.append(dict(index=d['r']['index'],photo_id=d['r']['photo_id'],taxon=d['r']['taxon'],group=d['r']['group'],mode='GrabCut+anatomical split',cm=metrics(d['baseline'],d['label']),**traits(d['baseline'],d)))
    return rows,preds
def summarize(rows):
    out={}
    for mode in sorted(set(r['mode'] for r in rows)):
        out[mode]={}
        for group in ['all','pale','pigmented']:
            r=[x for x in rows if x['mode']==mode and (group=='all' or x['group']==group)]
            if not r:continue
            c=np.array([x['cm'] for x in r]);s=c.sum(axis=0);den=s.sum(0)+s.sum(1)-s.diagonal()
            ious=np.divide(s.diagonal(),den,out=np.full(3,np.nan),where=den>0)
            # macro image IoUs only if class has annotated positives
            ims=[]
            for k in range(3):
                z=c[:,k,k]/np.maximum(1,c[:,:,k].sum(1)+c[:,k,:].sum(1)-c[:,k,k]);ims.append(float(z[c[:,k,:].sum(1)>0].mean()) if (c[:,k,:].sum(1)>0).any() else None)
            def err(k):
                v=[x[k] for x in r if x[k] is not None];return dict(n=len(v),median=float(np.median(v)) if v else None,mean=float(np.mean(v)) if v else None)
            head_tp=s[1:,1:].sum();head_den=s[1:,:].sum()+s[:,1:].sum()-head_tp
            out[mode][group]=dict(n=len(r),pooled_core_iou=ious.tolist(),macro_photo_core_iou=ims,head_core_iou=float(head_tp/head_den),accuracy=float(s.diagonal().sum()/s.sum()),chroma_error=err('chroma_abs_error'),angle_error=err('angle_abs_error'))
    return out
idx=np.arange(len(data));groups=[d['r']['group'] for d in data];sp=[d['r']['taxon'] for d in data]
rows,preds=run(StratifiedKFold(n_splits=4,shuffle=True,random_state=1227).split(idx,groups),'photo held out')
out=dict(class_names=list(CLASSES),annotation='coarse envelopes with ignored edge band, not exact segmentation truth',photo_cv=summarize(rows))
(a.out/'photo_cv_rows.json').write_text(json.dumps(rows,indent=2,allow_nan=False))
if not a.skip_taxon:
    r2,_=run(LeaveOneGroupOut().split(idx,groups=sp),'taxon held out')
    out['taxon_cv']=summarize(r2);(a.out/'taxon_cv_rows.json').write_text(json.dumps(r2,indent=2,allow_nan=False))
(a.out/'summary.json').write_text(json.dumps(out,indent=2,allow_nan=False));print(json.dumps(out,indent=2),flush=True)
# final trained candidate for later inference; CV predictions remain held-out.
for mode in [2]:
    model=train(np.concatenate([d['train'+str(mode)] for d in data]),np.concatenate([d['y'] for d in data]))
    joblib.dump(model,a.out/f'model-{mode}.joblib',compress=3)
colors=np.array([[0,0,0],[235,96,170],[32,195,147]],np.uint8)
def overlay(rgb,pred,ref=False):
    vis=rgb.copy()
    if ref:
        for k in [0,1,2]:
            m=pred==k
            if k==0:vis[m]=(vis[m]*.65).astype('uint8')
            else:vis[m]=(.55*vis[m]+.45*colors[k]).astype('uint8')
        return vis
    for k in [0,1,2]:
        m=pred==k
        if k==0:vis[m]=(vis[m]*.40+140).astype('uint8')
        else:vis[m]=(.48*vis[m]+.52*colors[k]).astype('uint8')
    return vis
for page,start in enumerate(range(0,len(data),6),1):
    ds=data[start:start+6];fig,axs=plt.subplots(len(ds),4,figsize=(9,2.2*len(ds)),squeeze=False)
    for ii,d in enumerate(ds):
        i=start+ii;rgb=cv2.cvtColor(d['bgr'],cv2.COLOR_BGR2RGB)
        for j,(ax,lab) in enumerate(zip(axs[ii],['Original','Coarse reference','GrabCut + split','Organ model + anatomical prior'])):
            ax.axis('off')
            if ii==0:ax.set_title(lab,fontsize=9)
            if j==0:ax.imshow(rgb);ax.text(.5,-.03,f"{d['r']['index']} {d['r']['taxon'].replace('Cirsium ','')}",ha='center',va='top',transform=ax.transAxes,fontsize=8)
            else:ax.imshow(overlay(rgb,[d['label'],d['baseline'],preds[(i,2)]][j-1],j==1))
    fig.suptitle('Pink = florets | Green = involucral bracts | Held-out photo predictions',fontsize=11);fig.tight_layout(rect=[0,0,1,.97]);fig.savefig(a.out/f'comparison-{page}.jpg',dpi=115);plt.close(fig)
