"""The adopted legacy foreground + direct PCA projection geometry.
No GrabCut, raster rotation, or changes to colour/orientation.
Use the archived YOLO-box crop (12% padding) as input.
"""
import numpy as np
import cv2
from pathlib import Path
import importlib.util

def load_legacy(path):
    spec=importlib.util.spec_from_file_location("legacy_mask_reference", Path(path))
    old=importlib.util.module_from_spec(spec)
    spec.loader.exec_module(old)
    return old

def foreground(legacy, bgr):
    mask,_=legacy.central_foreground(bgr)
    size=max(3,int(round(min(mask.shape)*.055))|1)
    element=cv2.getStructuringElement(cv2.MORPH_ELLIPSE,(size,size))
    body=cv2.morphologyEx(mask,cv2.MORPH_OPEN,element)
    body=cv2.morphologyEx(body,cv2.MORPH_CLOSE,element)
    return legacy.largest_central_component(body).astype(bool)

def axes(mask):
    y,x=np.where(mask)
    if len(x)<20:
        return None
    p=np.column_stack((x,y)).astype(float)
    center=p.mean(0)
    _,v=np.linalg.eigh(np.cov(p.T))
    basis=v[:,::-1]
    q=(p-center)@basis
    lower=q.min(0)
    upper=q.max(0)
    extent=upper-lower+1
    return center,basis,lower,upper,extent

def measure(legacy,bgr):
    result=axes(foreground(legacy,bgr))
    return float(result[-1][0]/result[-1][1]) if result else np.nan
