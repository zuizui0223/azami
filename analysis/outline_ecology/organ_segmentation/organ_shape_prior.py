"""Add a soft signed anatomical-location prior, never a hard segmentation mask."""
import cv2,numpy as np
from organ_segmenter import features,resize_work
def features_with_anatomy(bgr,grab,an):
    b,g=resize_work(bgr,grab);f=features(b,g)
    h,w=f.shape[:2];y,x=np.mgrid[0:h,0:w].astype('float32');scale=max(h,w)
    extra=np.zeros((h,w,7),np.float32)
    if an is not None:
        c=cv2.resize(an['crown'].astype('uint8'),(w,h),interpolation=cv2.INTER_NEAREST)
        t=cv2.resize(an['base'].astype('uint8'),(w,h),interpolation=cv2.INTER_NEAREST)
        if c.any() and t.any():
            cy,cx=np.where(c);ty,tx=np.where(t);a=np.array([cx.mean(),cy.mean()]);z=np.array([tx.mean(),ty.mean()])
            mid=(a+z)/2;v=(a-z)/max(np.linalg.norm(a-z),1);pp=((x-mid[0])*v[0]+(y-mid[1])*v[1])/scale
            extra[:,:,0]=c;extra[:,:,1]=t;extra[:,:,2]=pp
            extra[:,:,3]=(np.hypot(x-z[0],y-z[1])-np.hypot(x-a[0],y-a[1]))/scale
            extra[:,:,4]=np.hypot(x-mid[0],y-mid[1])/scale
            extra[:,:,5]=min(1.,an['split_score']/50)
            extra[:,:,6]=1.
    return np.concatenate([f,extra],axis=-1)
