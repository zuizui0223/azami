"""Infer three organ masks from a local head crop using a trusted trained model.
The --guided model uses supplied detector bbox or an inset crop rectangle.
Output indexed PNG (0,1,2), per-organ masks, overlay, and provisional traits.
"""
import argparse,json,sys
from pathlib import Path
import cv2,joblib,numpy as np
from PIL import Image,ImageOps
from organ_segmenter import resize_work,features,predict,masks_and_traits
from organ_shape_prior import features_with_anatomy
ROOT=Path(__file__).resolve().parent.parent
for q in [ROOT,ROOT/'analysis/outline_ecology']:sys.path.insert(0,str(q))
from grabcut_trait_pilot import segment
from corolla_anatomy_v2 import estimate
p=argparse.ArgumentParser();p.add_argument('image',type=Path);p.add_argument('model',type=Path);p.add_argument('out',type=Path);p.add_argument('--guided',action='store_true');p.add_argument('--shape',action='store_true');p.add_argument('--bbox',nargs=4,type=int);a=p.parse_args()
a.out.mkdir(exist_ok=True,parents=True)
im=ImageOps.exif_transpose(Image.open(a.image)).convert('RGB');w,h=im.size
rgb=np.asarray(im);bgr=cv2.cvtColor(rgb,cv2.COLOR_RGB2BGR);g=None
if a.guided or a.shape:
    bbox=a.bbox or [round(.10*w),round(.10*h),round(.90*w),round(.90*h)]
    g,_=segment(im,bbox)
bw,gw=resize_work(bgr,g);model=joblib.load(a.model)
f=features_with_anatomy(bgr,g,estimate(bgr,g)) if a.shape else features(bw,gw);assert f.shape[-1]==model.n_features_in_,'model mode mismatch'
labels,prob=predict(model,f,bgr.shape[:2]);t=masks_and_traits(bgr,labels)
cv2.imwrite(str(a.out/'labels.png'),labels)
for k in ['head','crown','involucre']:cv2.imwrite(str(a.out/f'{k}.png'),255*t.pop(k).astype('uint8'))
palette=np.array([[0,0,0],[235,96,170],[32,195,147]],np.uint8)
overlay=rgb.copy();m=labels>0;overlay[~m]=(overlay[~m]*.45+130).astype('uint8');overlay[m]=(.50*overlay[m]+.50*palette[labels[m]]).astype('uint8')
Image.fromarray(overlay).save(a.out/'overlay.jpg')
np.savez_compressed(a.out/'probability.npz',probability=prob.astype('float16'))
(a.out/'traits.json').write_text(json.dumps(t,indent=2,allow_nan=False))
print(json.dumps(t,indent=2))
