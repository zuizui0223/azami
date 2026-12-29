"""Benchmark fixed candidate on actual photo bytes, with pre-prediction references.
Roll arm rotates real photographs; known applied roll is not recovered original gravity.
"""
import argparse,hashlib,io,json,math,sys
from pathlib import Path
import numpy as np
import cv2
from PIL import Image,ImageOps
ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT/'analysis/outline_ecology'))
from grabcut_trait_pilot import crop,segment,V,measures
from corolla_anatomy_v2 import estimate
from axis import candidate,angle,unit,background_roll,up_for_roll
cv2.setNumThreads(1)
def clean(v):
    if isinstance(v,(float,np.floating)):return float(v) if np.isfinite(v) else None
    if isinstance(v,np.ndarray):return v.tolist()
    if isinstance(v,np.integer):return int(v)
    if isinstance(v,dict):return {k:clean(x) for k,x in v.items()}
    if isinstance(v,(tuple,list)):return [clean(x) for x in v]
    return v
def orig_ref(r,w,h):
    b=np.asarray(r['bbox_normalized'])*[w,h,w,h]
    b=np.asarray(b,int)
    if 'ref_full' in r:
        ref=None if r['ref_full'] is None else np.asarray(r['ref_full'])*[w,h]
    elif r['base'] is not None:
        dx,dy=b[2:]-b[:2];l=max(0,int(b[0]-.12*dx));t=max(0,int(b[1]-.12*dy));R=min(w,int(b[2]+.12*dx));B=min(h,int(b[3]+.12*dy))
        ref=np.asarray([r['base'],r['tip']])*[R-l,B-t]+[l,t]
    else:ref=None
    return b,ref
def rotation(rgb,b,phi):
    h,w=rgb.shape[:2];c=(w/2,h/2);mat=cv2.getRotationMatrix2D(c,-phi,1.)
    corners=np.array([[0,0],[w,0],[w,h],[0,h]],float)@mat[:,:2].T+mat[:,2]
    lo=np.floor(corners.min(0));hi=np.ceil(corners.max(0));mat[:,2]-=lo
    size=tuple((hi-lo).astype(int));im=cv2.warpAffine(rgb,mat,size,borderMode=cv2.BORDER_REPLICATE)
    valid=cv2.warpAffine(np.ones((h,w),np.uint8),mat,size,flags=cv2.INTER_NEAREST).astype(bool)
    x,y,X,Y=b;p=np.array([[x,y],[X,y],[X,Y],[x,Y]])@mat[:,:2].T+mat[:,2]
    nb=[int(np.floor(p[:,0].min())),int(np.floor(p[:,1].min())),int(np.ceil(p[:,0].max())),int(np.ceil(p[:,1].max()))]
    nb=np.array(nb);nb[[0,2]]=nb[[0,2]].clip(0,size[0]);nb[[1,3]]=nb[[1,3]].clip(0,size[1])
    return im,nb,valid
def exact_pca(head,context):
    a=V.orientation_measurement_v2(head,context);f=V.orientation_measurement_v2(cv2.flip(head,1),cv2.flip(context,1))
    status,_=V.MEASURE.status_orientation(a,f,.65,20.)
    av=a.get('angle_degrees');fv=f.get('angle_degrees')
    return (float(np.mean([av,fv])) if status=='usable' else None),status
def one(rgb,b,phi,valid=None):
    full=Image.fromarray(rgb);cr,bb=crop(full,b);head=cv2.cvtColor(np.array(cr),cv2.COLOR_RGB2BGR);fullbgr=cv2.cvtColor(rgb,cv2.COLOR_RGB2BGR)
    # Same context and manually localized box for all methods; production gate
    # reconstructed using a 60%-padded context, not the archived exact context.
    x,y,X,Y=b;dx=X-x;dy=Y-y;h,w=rgb.shape[:2]
    ctx=fullbgr[max(0,int(y-.6*dy)):min(h,int(Y+.6*dy)),max(0,int(x-.6*dx)):min(w,int(X+.6*dx))]
    exact,status=exact_pca(head,ctx)
    old,_=V.MEASURE.central_foreground(head);p=measures(head,old.astype(bool))
    g,route=segment(cr,bb);a=estimate(head,g);q=candidate(head,g);v=q.get('axis')
    gate=v if q['view']=='side_supported' else None
    bg=background_roll(fullbgr,b,valid)
    return dict(legacy_benchmark=angle(p['axis']),legacy_production_gate=exact,production_status=status,
          legacy_known_roll=angle(p['axis'],up_for_roll(phi)),anatomy_v2=clean(a['angle']) if a else None,
          anatomical_landmark=angle(q.get('raw')),organ_consensus=angle(v),organ_view_gate=angle(gate),
          organ_known_roll=angle(gate,up_for_roll(phi)),
          organ_bg_roll=angle(gate,up_for_roll(bg['roll'])) if bg['roll'] is not None else None,
          background=bg,view=q['view'],cue_disagreement=q.get('cue_disagreement'),separation=q.get('separation'),
          crown_roundness=q.get('crown_roundness'),base_fraction=q.get('base_fraction'),route=route,
          box=b,axis_landmark=q.get('axis'),landmark_base=q.get('base'),landmark_crown=q.get('crown'))
def main():
    p=argparse.ArgumentParser();p.add_argument('manifest',type=Path);p.add_argument('cache',type=Path);p.add_argument('output',type=Path);p.add_argument('--roll',action='store_true');args=p.parse_args()
    rows=[]
    for i,r in enumerate(json.loads(args.manifest.read_text())):
        if r.get('bbox_normalized') is None:continue
        data=(args.cache/f"{r['photo_id']}.jpg").read_bytes();assert hashlib.sha256(data).hexdigest()==r['sha256']
        rgb=np.array(ImageOps.exif_transpose(Image.open(io.BytesIO(data))).convert('RGB'));h,w=rgb.shape[:2]
        b,ref=orig_ref(r,w,h)
        refv=unit(ref[1]-ref[0]) if ref is not None else None
        ar=angle(refv)
        for phi in ([0,-30,-15,15,30] if args.roll else [0]):
            im,bb,valid=rotation(rgb,b,phi) if phi else (rgb,b,None)
            result=one(im,bb,phi,valid)
            # Reference is always original image-frame angle, not gravity.
            rows.append(clean(dict(photo_id=r['photo_id'],taxon=r['taxon'],photo_index=r.get('ordinal',i+1),group=r.get('group'),visual_view=r.get('view'),reference_angle=ar,roll=phi,**result)))
        print(i+1,r['photo_id'],ar,rows[-1]['view'],flush=True)
    args.output.parent.mkdir(parents=True,exist_ok=True);args.output.write_text(json.dumps(rows,indent=2,allow_nan=False))
if __name__=='__main__': main()
