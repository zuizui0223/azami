"""Run frozen v2 measurement functions and eligibility on licensed high-resolution visual examples.
Manual head localisation (not detector predictions); no ecological dataset inclusion.
"""
import importlib.util, json, math, csv
from pathlib import Path
import cv2, numpy as np
from PIL import Image, ImageOps
D=Path(__file__).parent
def import_module(path):
 s=importlib.util.spec_from_file_location('v2',path);m=importlib.util.module_from_spec(s);s.loader.exec_module(m);return m
v2=import_module(D/'code/56_run_primary_traits_continuous_v2.py');M=v2.MEASURE
# Initial hand selected bounding rectangles enclose visible heads.
BOXES={
715873792:(215,263,590,755),662625154:(355,183,725,535),
305079345:(408,445,600,668),250376521:(240,581,575,858),
425811173:(90,196,215,350),698838342:(121,110,760,705),
676936659:(145,318,590,625),658975437:(312,233,718,460),
675717722:(180,134,795,650),776692931:(310,221,631,529),
777055083:(254,243,626,520),554203779:(218,236,500,600),
224148214:(145,550,285,838),
296434863:(26,154,580,850),171892443:(410,265,655,480),213081801:(282,86,590,337),688466841:(78,330,442,650),42964239:(540,165,730,446),403996706:(347,265,578,512),
}
def pad(b,p,w,h):
 x,y,X,Y=b;dx=(X-x)*p;dy=(Y-y)*p
 return max(0,int(x-dx)),max(0,int(y-dy)),min(w,int(X+dx)),min(h,int(Y+dy))
def crop(im,b):x,y,X,Y=b;return im[y:Y,x:X].copy()
def mean(a,b,k):return M.finite_mean(a.get(k),b.get(k))
def analyze(id,b):
 im=cv2.cvtColor(np.asarray(ImageOps.exif_transpose(Image.open(D/'large'/f'{id}.jpg')).convert('RGB')),cv2.COLOR_RGB2BGR)
 h,w=im.shape[:2];bb=pad(b,.12,w,h);cb=pad(b,1.5,w,h);tight=crop(im,bb);ctx=crop(im,cb);flip=cv2.flip(tight,1);cf=cv2.flip(ctx,1)
 ca=v2.colour_measurement_v2(tight);cc=v2.colour_measurement_v2(flip)
 sa=M.shape_measurement(tight);ss=M.shape_measurement(flip)
 oa=v2.orientation_measurement_v2(tight,ctx);oo=v2.orientation_measurement_v2(flip,cf)
 cs=M.status_colour(ca,cc,.55);sh=M.status_shape(sa,ss,.50);os=M.status_orientation(oa,oo,.65,20)
 return {'id':id,'bbox':b,'tight_bbox':bb,'context_bbox':cb,'angle':mean(oa,oo,'angle_degrees'),'chroma':mean(ca,cc,'median_lab_chroma'),'ratio':mean(sa,ss,'aspect_ratio'),'orientation_status':os[0],'orientation_confidence':os[1],'colour_status':cs[0],'colour_confidence':cs[1],'shape_status':sh[0],'shape_confidence':sh[1],'original_angle':oa.get('angle_degrees'),'flip_angle':oo.get('angle_degrees'),'shape_original':sa.get('aspect_ratio'),'chroma_original':ca.get('median_lab_chroma')},(im,tight,ctx)
if __name__=='__main__':
 res=[]
 for id,b in BOXES.items():
  try:
   r,_=analyze(id,b);res.append(r);print(id,*[round(r[k],2) for k in ['angle','chroma','ratio']],r['orientation_status'],r['colour_status'],r['shape_status'],round(r['orientation_confidence'],2))
  except Exception as e: print(id,repr(e))
 (D/'example_results.json').write_text(json.dumps(res,indent=2))
