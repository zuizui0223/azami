"""Candidate angle/chroma on a supplied mask, preserving the v2 floral-pixel rule.
This is a pilot, not an adopted replacement for the archived angle/chroma."""
import importlib.util,math,sys
from pathlib import Path
import cv2,numpy as np
ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT/'analysis/outline_remeasurement'))
from remeasure_outline import grab,seeded,projected,crop
spec=importlib.util.spec_from_file_location("v2",ROOT/'legacy/ch1_global/v2/56_run_primary_traits_continuous_v2.py')
V=importlib.util.module_from_spec(spec);spec.loader.exec_module(V)
def segment(im,b):
    m=grab(im,b);route="rectangle"
    if not np.isfinite(projected(m)):m=seeded(im,b);route="seeded_rescue"
    return m,route
def measures(bgr,m):
    fl,ms,ch=V._exclusive_colour_masks(bgr,m)
    base=ch["base"];n=int(base.sum());total=int(fl.sum())
    angle=colour=float("nan");axis=None;center=None;anisotropy=np.nan
    sel=np.zeros(m.shape,bool)
    if n>=20 and total>=max(12,int(n*.025)) and total/n>=.035:
        top=sorted(ms,key=lambda k:(-int(ms[k].sum()),k))[0]
        sel=ms["redmagenta"] if top=="redmagenta" else fl
        a,b=ch["a_axis"],ch["b_axis"]
        colour=float(np.median(np.hypot(a[sel]-128,b[sel]-128)))
    yy,xx=np.where(m);fy,fx=np.where(fl)
    if len(xx)>=30 and len(fx)>=max(12,int(len(xx)*.025)):
        pts=np.column_stack((xx,yy)).astype(float);center=pts.mean(0)
        val,vec=np.linalg.eigh(np.cov(pts.T));axis=vec[:,-1]
        anisotropy=float(val[-1]/max(val[0],1e-9))
        sign=float(np.median((np.column_stack((fx,fy))-center)@axis))
        if abs(sign)>=.004*math.hypot(*m.shape) and anisotropy>=1.2:
            axis*=1 if sign>=0 else -1
            angle=math.degrees(math.acos(np.clip(-axis[1],-1,1)))
        else:axis=None
    return dict(angle=angle,chroma=colour,anisotropy=anisotropy,axis=axis,center=center,selected=sel)
