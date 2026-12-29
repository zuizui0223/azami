"""Conditional camera roll estimation using a *human identified true sea horizon*
ROI. No plant axes, local slopes, fences, coastline or EXIF Orientation may
stand in for gravity. Original manual horizon is a proxy, not calibrated roll."""
import json,math
from pathlib import Path
import cv2,numpy as np
D=Path(__file__).resolve().parent;ROOT=D.parents[1]
C=ROOT/'pose_multiview/images'
# two image-plane horizons visibly identifiable in one coastal observation.
# 375x500 originals; wide axis-aligned bands around horizon, not line slope.
CUES=[dict(photo_id=303104158,roi=[5,94,370,132],line=[[20,109],[355,124]]),
      dict(photo_id=303104190,roi=[5,29,370,53],line=[[20,42],[355,40]])]
def roll(im,roi,valid=None):
    gray=cv2.GaussianBlur(cv2.cvtColor(im,cv2.COLOR_BGR2GRAY),(5,5),0)
    ed=cv2.Canny(gray,12,25);x,y,X,Y=roi;mask=np.zeros(gray.shape,np.uint8);mask[y:Y,x:X]=1
    if valid is not None:mask&=cv2.erode(valid,np.ones((9,9),np.uint8))
    ed[mask==0]=0
    lines=cv2.HoughLinesP(ed,1,np.pi/180,threshold=30,minLineLength=80,maxLineGap=15)
    if lines is None:return dict(roll=None,n=0,concentration=None)
    seg=lines.reshape(-1,4);delta=seg[:,2:]-seg[:,:2]
    phi=(np.degrees(np.arctan2(delta[:,1],delta[:,0]))+90)%180-90
    ln=np.linalg.norm(delta,axis=1);ok=abs(phi)<=45;phi,ln=phi[ok],ln[ok]
    if not len(phi):return dict(roll=None,n=0,concentration=None)
    # longest-line circular consensus; require strong agreement and sufficient support.
    a=np.radians(phi);z=np.sum(ln*np.exp(2j*a))/sum(ln);est=float(np.degrees(np.angle(z)/2));con=float(abs(z))
    return dict(roll=est if con>=.9 and ln.sum()>=120 else None,n=len(phi),concentration=con)
def rotate(im,roi,theta):
    h,w=im.shape[:2];M=cv2.getRotationMatrix2D((w/2,h/2),-theta,1)
    pts=np.array([[0,0],[w,0],[w,h],[0,h]])@M[:,:2].T+M[:,2]
    lo=np.floor(pts.min(0));hi=np.ceil(pts.max(0));M[:,2]-=lo;size=tuple((hi-lo).astype(int))
    image=cv2.warpAffine(im,M,size,borderMode=cv2.BORDER_REPLICATE)
    valid=cv2.warpAffine(np.ones((h,w),np.uint8),M,size,flags=cv2.INTER_NEAREST)
    x,y,X,Y=roi;p=np.array([[x,y],[X,y],[X,Y],[x,Y]])@M[:,:2].T+M[:,2]
    # only axis-aligned bounding ROI passed to estimator; no rotation angle supplied.
    b=np.r_[np.floor(p.min(0)),np.ceil(p.max(0))].astype(int);b[[0,2]]=b[[0,2]].clip(0,size[0]);b[[1,3]]=b[[1,3]].clip(0,size[1])
    return image,b,valid
def main():
    rows=[]
    for r in CUES:
        im=cv2.imread(str(C/f"{r['photo_id']}.jpg"));p=np.diff(np.asarray(r['line']),axis=0)[0];ref=float(np.degrees(np.arctan2(p[1],p[0])))
        for theta in [0,-30,-15,15,30]:
            image,b,valid=rotate(im,r['roi'],theta) if theta else (im,r['roi'],None)
            res=roll(image,b,valid);e=None if res['roll'] is None else abs(res['roll']-(ref+theta))
            rows.append(dict(photo_id=r['photo_id'],added_roll=theta,visual_horizon_deg=ref+theta,estimated=res['roll'],abs_error=e,**{k:v for k,v in res.items() if k!='roll'}))
    out=dict(cues=CUES,n_source_photos=2,n_source_observations=1,n_open_flower_eligible=0,rows=rows,median_abs_error=float(np.median([r['abs_error'] for r in rows if r['abs_error'] is not None])),n_outputs=sum(r['abs_error'] is not None for r in rows),warning='Manually nominated horizon bands; known synthetic rotation only for stress test. No absolute camera calibration or 3D orientation. Horizon controls are not open-flower targets. Exploratory algorithm prototyped on these two photographs.')
    (D/'horizon_results.json').write_text(json.dumps(out,indent=2));print(out)
if __name__=='__main__':main()
