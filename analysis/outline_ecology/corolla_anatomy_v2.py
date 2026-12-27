"""Anatomical two-region candidate, independent of legacy angle and colour masks.

All thresholds fixed in the development code. Head foreground is from GrabCut.
The region split uses robust longitudinal Lab/width profiles. Direction comes
from a soft corolla-vs-involucre cue (not from a floral-pixel threshold).
Chroma uses all original pixels of the distal segmented zone, not a hue subset.
Projected angle is not a 3-D inclination. Ambiguous cases are flagged.
"""
import math
import cv2
import numpy as np

def estimate(bgr, mask):
    mask=np.asarray(mask,bool)
    y,x=np.nonzero(mask)
    if len(x)<50:return None
    p=np.column_stack((x,y)).astype(float); center=p.mean(0)
    val,vec=np.linalg.eigh(np.cov(p.T));a0=math.atan2(vec[1,-1],vec[0,-1])
    anis=float(val[-1]/max(val[0],1e-9))
    # Use a fixed spatial subsample for the profile; measure on full original mask.
    stride=max(1,int(np.ceil(len(x)/18000)))
    q=p[::stride]-center
    lab=cv2.cvtColor(bgr,cv2.COLOR_BGR2LAB).astype(float)
    colors=lab[y[::stride],x[::stride]]
    edges=np.linspace(0.,1.,25)
    candidates=[]
    for angle in a0+np.arange(12)*np.pi/12:
        axis=np.array([np.cos(angle),np.sin(angle)])
        z=q@axis;lo,hi=np.quantile(z,[.02,.98]);span=hi-lo
        if span<8:continue
        t=(z-lo)/span;cross=q@np.array([-axis[1],axis[0]])
        f=np.full((24,4),np.nan)
        for j,(l,h) in enumerate(zip(edges[:-1],edges[1:])):
            m=(t>=l)&(t<h)
            if np.sum(m)<4:continue
            f[j,:3]=np.median(colors[m],axis=0)
            f[j,3]=np.ptp(np.quantile(cross[m],[.05,.95]))/span
        for i in range(5,20):
            l=f[max(0,i-4):i];r=f[i:min(24,i+4)]
            if not np.isfinite(l).all() or not np.isfinite(r).all():continue
            # Local discontinuity plus sustained color contrast; avoid isolated tips.
            m1=t<edges[i];m2=~m1
            if min(m1.sum(),m2.sum())<.12*len(t):continue
            c1=np.median(colors[m1],axis=0);c2=np.median(colors[m2],axis=0)
            diff=c2-c1
            local=(np.mean(r,axis=0)-np.mean(l,axis=0))*[.7,1.,.8,35.]
            contrast=np.linalg.norm(local)
            sustained=np.linalg.norm(diff*[.7,1.,.8])
            # Involucre frequently green/brown and darker, but not always:
            # use broad signed opponent/lightness cue and terminal taper.
            cue=float(.55*diff[0]+.9*diff[1]-.30*diff[2])
            end1=f[1:5,3];end2=f[-5:-1,3]
            if np.isfinite(end1).any() and np.isfinite(end2).any():
                cue+=10*(np.nanmedian(end2)-np.nanmedian(end1))
            # Prefer anatomical split with sustained contrast and plausible axis.
            align=abs(np.dot(axis,vec[:,-1]))
            score=(.57*contrast+.43*sustained)*(.85+.15*align)
            score*=.8+.2*min(1.,abs(cue)/15.)
            candidates.append((float(score),float(cue),axis,lo,span,float(edges[i]),float(contrast)))
    if not candidates:return None
    score,cue,axis,lo,span,cut,contrast=max(candidates,key=lambda c:c[0])
    t=((p-center)@axis-lo)/span
    select=t>=cut if cue>=0 else t<cut
    if min(select.sum(),(~select).sum())<25:return None
    crown=np.zeros(mask.shape,bool);crown[y[select],x[select]]=True
    base=mask&~crown
    v=p[select].mean(0)-p[~select].mean(0);v/=max(np.linalg.norm(v),1e-9)
    angle=math.degrees(math.acos(np.clip(-v[1],-1,1)))
    c=lab[crown];chroma=float(np.median(np.hypot(c[:,1]-128,c[:,2]-128)))
    # Return candidate and explicit quality diagnostics; abstention, not automatic fallback.
    confident=bool(abs(cue)>=5 and score>=8 and (anis>=1.12 or abs(cue)>=12))
    return dict(crown=crown,base=base,angle=angle if confident else float('nan'),
                chroma=chroma if confident else float('nan'),raw_angle=angle,raw_chroma=chroma,
                axis=v,split_score=score,sign_cue=cue,cut=cut,anisotropy=anis,
                confident=confident)
