"""Photo-plane axis, view assessability and explicitly qualified roll correction.
No estimate of absolute gravity from plant stems or background lines alone.
Frozen candidate: no tuning on fresh visual references or climate outcomes.
"""
import math
import numpy as np
import cv2
from PIL import Image
from grabcut_trait_pilot import V, measures, segment
from corolla_anatomy_v2 import estimate

def unit(v):
    v=np.asarray(v,float)
    n=np.linalg.norm(v)
    return v/n if n>1e-8 else None

def angle(v,up=(0.,-1.)):
    if v is None: return None
    a,b=unit(v),unit(up)
    return None if a is None or b is None else float(np.degrees(np.arccos(np.clip(a@b,-1,1))))

def pts(mask):
    y,x=np.nonzero(mask)
    return np.column_stack((x,y)).astype(float)

def robust_landmarks(crown,base):
    c,b=pts(crown),pts(base)
    if min(len(c),len(b))<25:return None
    cc=np.median(c,axis=0)
    v=unit(cc-np.median(b,axis=0))
    if v is None:return None
    # Basal attachment approximated by the median proximal 20% of involucral pixels.
    z=b@v
    bp=np.median(b[z<=np.quantile(z,.20)],axis=0)
    v=unit(cc-bp)
    if v is None:return None
    t=np.array([-v[1],v[0]])
    width=float(np.ptp(np.quantile(c@t,[.05,.95])))
    extent=float(np.linalg.norm(cc-bp))
    val=np.linalg.eigvalsh(np.cov(c.T))
    roundness=float(np.sqrt(max(0,val[0])/max(val[-1],1e-8)))
    return dict(axis=v,crown=cc,base=bp,crown_roundness=roundness,
                separation=extent/max(width,1.),base_fraction=len(b)/(len(b)+len(c)))

def candidate(bgr,mask):
    mask=np.asarray(mask,bool)
    a=estimate(bgr,mask)
    if a is None:return dict(axis=None,view='unassessable',raw=None)
    r=robust_landmarks(a['crown'],a['base'])
    if r is None:return dict(axis=None,view='unassessable',raw=None)
    v=r['axis']
    # Independent photometric organ cue; agreement is a reliability check,
    # not a substitute for a labeled anatomical reference.
    floral,_,_=V._exclusive_colour_masks(bgr,mask)
    f=robust_landmarks(floral,mask&~floral)
    d=angle(v,f['axis']) if f is not None else None
    # Image assessability proxy: separation of the organs relative to
    # transverse crown width; a round crown alone does not prove frontal viewing.
    view='side_supported' if r['separation']>=.70 and r['base_fraction']>=.20 else 'oblique_or_frontal_risk'
    if r['crown_roundness']>.80 and r['separation']<.85:view='oblique_or_frontal_risk'
    # Anatomical and photometric directions must agree; avoid 180-degree sign errors.
    # A clear non-colour anatomical contrast can supply a candidate when the
    # photometric cue is missing, with a stricter contrast criterion.
    ok=a['confident'] and ((d is not None and d<=35) or (d is None and a['split_score']>=25 and abs(a['sign_cue'])>=20))
    fused=unit(v+f['axis']) if ok and f is not None else v
    return {**r,'raw':v,'axis':fused if ok else None,'view':view,'cue_disagreement':d,
            'split_score':a['split_score'],'sign_cue':a['sign_cue']}

def background_roll(bgr,box,valid=None):
    """Exploratory dominant Manhattan frame hypothesis; never call it measured roll.
    Mask out target and padded regions. Strong plant lines can still fool it.
    """
    h,w=bgr.shape[:2]
    gray=cv2.cvtColor(bgr,cv2.COLOR_BGR2GRAY)
    ed=cv2.Canny(cv2.GaussianBlur(gray,(5,5),0),45,120)
    x,y,X,Y=map(int,box);pad=int(.15*max(X-x,Y-y))
    ed[max(0,y-pad):min(h,Y+pad),max(0,x-pad):min(w,X+pad)]=0
    # ignore warped-image boundary and its artificial fill
    if valid is not None:ed[~cv2.erode(valid.astype('uint8'),np.ones((9,9),np.uint8)).astype(bool)]=0
    edge=max(5,int(.035*min(h,w)));ed[:edge]=ed[-edge:]=0;ed[:,:edge]=ed[:,-edge:]=0
    lines=cv2.HoughLinesP(ed,1,np.pi/180,threshold=max(18,int(.08*min(h,w))),
                         minLineLength=max(20,int(.18*min(h,w))),maxLineGap=max(5,int(.025*min(h,w))))
    if lines is None:return dict(roll=None,concentration=None,n=0,status='no_cue')
    xy=np.asarray(lines).reshape(-1,4)
    delta=xy[:,2:]-xy[:,:2];length=np.linalg.norm(delta,axis=1)
    phi=np.arctan2(delta[:,1],delta[:,0])
    z=np.sum(length*np.exp(4j*phi))/sum(length)
    roll=float(np.degrees(np.angle(z)/4)) # modulo 90 degrees
    concentration=float(abs(z))
    # Need support in both perpendicular directions; reduces single-stem dominance.
    dev=(np.degrees(phi)-roll)%180
    horiz=np.minimum(dev,180-dev)<=12
    vert=abs(dev-90)<=12
    if len(xy)<4 or concentration<.78 or min(length[horiz].sum(),length[vert].sum())<.25*min(h,w):
        return dict(roll=None,concentration=concentration,n=len(xy),status='ambiguous_background')
    return dict(roll=roll,concentration=concentration,n=len(xy),status='uncertified_background_hypothesis')

def up_for_roll(roll):
    # image-coordinate rotation of the physical up vector; roll clockwise.
    a=np.radians(roll)
    return np.array([np.sin(a),-np.cos(a)])

def score_candidate(bgr,mask,up=None):
    c=candidate(bgr,mask)
    if c['axis'] is None or c['view']!='side_supported':return None
    # Only provided independently measured gravity or known relative rotation
    # justifies a corrected result. Never silently assume image up is gravity.
    return angle(c['axis'],up if up is not None else (0.,-1.))
