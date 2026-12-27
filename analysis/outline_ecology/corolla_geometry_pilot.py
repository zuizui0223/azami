"""Development pilot: anatomy-gated chroma using the adopted GrabCut foreground.
Reference polygons are coarse visual annotations on raw crops, not pixel ground
truth. Same images motivated development: results are not held-out validation.
"""
import cv2, numpy as np, math
from grabcut_trait_pilot import V, segment, measures

def geometry(bgr, mask, axis):
    """Split the mask along signed axis using joint Lab and width-profile change.
    Direction comes from the frozen legacy axis; no annotation enters the split.
    """
    if axis is None or mask.sum()<50:return None
    ys,xs=np.where(mask); p=np.column_stack((xs,ys)).astype(float)
    center=p.mean(0); axis=np.asarray(axis,float);axis/=np.linalg.norm(axis)
    q=(p-center)@axis; lo,hi=np.quantile(q,[.02,.98])
    if hi-lo<8:return None
    t=(q-lo)/(hi-lo)
    cross=(p-center)@np.array([-axis[1],axis[0]])
    lab=cv2.cvtColor(bgr,cv2.COLOR_BGR2LAB).astype(float)[mask]
    # Binned *median* colour and robust transverse width (no pixel-colour selection).
    edges=np.linspace(0,1,25)
    features=[]; counts=[]
    for a,b in zip(edges[:-1],edges[1:]):
        sel=(t>=a)&(t<b);counts.append(sel.sum())
        if sel.sum()<4: features.append([np.nan]*4);continue
        features.append([*np.median(lab[sel],axis=0),np.ptp(np.quantile(cross[sel],[.05,.95]))/(hi-lo)])
    f=np.array(features)
    # Relative channel scale fixed across all photographs, width contributes on
    # the order of a 20-unit Lab contrast. No color class thresholds.
    f=f*np.array([1.,1.,1.,40.])
    # Find a sustained contrast immediately on either side of a central boundary.
    scores=[]
    for i in range(7,18):
        left=f[i-4:i];right=f[i:i+4]
        if not np.isfinite(left).all() or not np.isfinite(right).all():continue
        score=np.linalg.norm(np.mean(right,axis=0)-np.mean(left,axis=0))
        scores.append((score,i))
    if not scores:return None
    score,i=max(scores);cut=edges[i]
    crown=np.zeros(mask.shape,bool);crown[ys[t>=cut],xs[t>=cut]]=True
    base=mask&~crown
    if min(crown.sum(),base.sum())<25:return None
    # Re-estimate angle from the centroids of the two anatomical zones.
    cy,cx=np.where(crown);by,bx=np.where(base)
    v=np.array([cx.mean()-bx.mean(),cy.mean()-by.mean()]);v/=np.linalg.norm(v)
    return dict(crown=crown,base=base,cut=float(cut),contrast=float(score),axis=v,
                angle=math.degrees(math.acos(np.clip(-v[1],-1,1))))
