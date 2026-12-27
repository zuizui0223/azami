"""Three-class thistle organ segmentation (experimental, not manuscript pipeline).
0 = background, 1 = visible floret crown, 2 = visible involucral bracts.
Head = union of classes 1 and 2. No prediction is restricted to GrabCut.
"""
from __future__ import annotations
import cv2
import numpy as np
from sklearn.ensemble import ExtraTreesClassifier
import math

CLASSES=('background','florets','involucre')
SIZE=160
def resize_work(bgr,mask=None):
    h,w=bgr.shape[:2];s=SIZE/max(h,w)
    size=(max(8,round(w*s)),max(8,round(h*s)))
    b=cv2.resize(bgr,size,interpolation=cv2.INTER_AREA if s<1 else cv2.INTER_LINEAR)
    g=None if mask is None else cv2.resize(mask.astype('uint8'),size,interpolation=cv2.INTER_NEAREST).astype(bool)
    return b,g

def features(bgr,grab=None):
    h,w=bgr.shape[:2];mn=min(h,w)
    lab=cv2.cvtColor(bgr,cv2.COLOR_BGR2LAB).astype('float32')/255.
    hsv=cv2.cvtColor(bgr,cv2.COLOR_BGR2HSV).astype('float32')
    sat=hsv[:,:,1]/255.;val=hsv[:,:,2]/255.
    hue=hsv[:,:,0]*np.pi/90
    y,x=np.mgrid[0:h,0:w].astype('float32')
    rx=(x-(w-1)/2)/max(w/2,1);ry=(y-(h-1)/2)/max(h/2,1)
    rad=np.sqrt(rx*rx+ry*ry)
    edge=np.minimum(np.minimum(x,w-1-x),np.minimum(y,h-1-y))/max(mn,1)
    border=(edge<.08);bm=np.median(lab[border],axis=0)
    f=[*np.moveaxis(lab,-1,0),sat,val,np.cos(hue)*sat,np.sin(hue)*sat,rad,edge,
       *np.moveaxis(lab-bm,-1,0),np.sqrt(np.sum((lab-bm)**2,axis=-1))]
    q=np.quantile(lab,[.10,.50,.90],axis=(0,1))
    f.extend(np.moveaxis((lab-q[1])/np.maximum(q[2]-q[0],.07),-1,0))
    gray=lab[:,:,0].copy()
    gx=cv2.Sobel(gray,cv2.CV_32F,1,0,ksize=3);gy=cv2.Sobel(gray,cv2.CV_32F,0,1,ksize=3)
    grad=cv2.magnitude(gx,gy)
    for frac in [.025,.06,.12]:
        sigma=max(.8,frac*mn)
        mean=cv2.GaussianBlur(lab,(0,0),sigma)
        f.extend(np.moveaxis(mean,-1,0));f.extend(np.moveaxis(lab-mean,-1,0))
        var=np.maximum(cv2.GaussianBlur(gray*gray,(0,0),sigma)-cv2.GaussianBlur(gray,(0,0),sigma)**2,0)
        f.extend([np.sqrt(var),cv2.GaussianBlur(grad,(0,0),sigma)])
    if grab is not None:
        # Soft prior only; classifier can recover pixels outside GrabCut.
        g=grab.astype('uint8');inside=cv2.distanceTransform(g,cv2.DIST_L2,3)/max(mn,1);outside=cv2.distanceTransform(1-g,cv2.DIST_L2,3)/max(mn,1)
        f.extend([g.astype(float),inside-outside,cv2.GaussianBlur(g.astype('float32'),(0,0),max(1,.05*mn))])
    return np.stack(f,axis=-1).astype('float32')

def train(X,y):
    model=ExtraTreesClassifier(n_estimators=80,min_samples_leaf=3,max_features='sqrt',random_state=1227,n_jobs=3,class_weight='balanced')
    model.fit(X,y);return model

def predict(model, feat, original_shape):
    h,w=feat.shape[:2]
    score=model.predict_proba(feat.reshape(-1,feat.shape[-1])).reshape(h,w,-1).astype('float32')
    # Slight spatial smooth; don't constrain to head mask.
    score=cv2.GaussianBlur(score,(3,3),.65)
    probs=cv2.resize(score,(original_shape[1],original_shape[0]),interpolation=cv2.INTER_LINEAR)
    pred=np.array(model.classes_,dtype='uint8')[probs.argmax(-1)]
    return pred,probs

def masks_and_traits(bgr,pred):
    crown=pred==1;base=pred==2;head=crown|base
    lab=cv2.cvtColor(bgr,cv2.COLOR_BGR2LAB).astype('float32')
    ch=np.hypot(lab[:,:,1]-128,lab[:,:,2]-128)
    chroma=float(np.median(ch[crown])) if crown.sum()>=10 else None
    angle=None
    if min(crown.sum(),base.sum())>=10:
        cy,cx=np.where(crown);by,bx=np.where(base)
        v=np.array([cx.mean()-bx.mean(),cy.mean()-by.mean()])
        if np.linalg.norm(v)>=.05*np.hypot(*pred.shape):
            angle=math.degrees(math.acos(np.clip(-v[1]/np.linalg.norm(v),-1,1)))
    ratio=None
    y,x=np.where(head)
    if len(x)>20:
        p=np.column_stack((x,y));_,v=np.linalg.eigh(np.cov(p.T));d=np.ptp((p-p.mean(0))@v[:,::-1],axis=0)+1
        ratio=float(d[0]/d[1])
    return dict(head=head,crown=crown,involucre=base,chroma=chroma,angle=angle,projected_ratio=ratio)
