"""Frozen four-way factorial comparison on two existing photo-blind panels.
A legacy gate; B identical legacy PCA/confidence/flip gate with GrabCut mask;
C frozen 4-rotation keypoints and unmasked validity gate; D same network and
same unmasked validity gate, with GrabCut background replaced by ImageNet mean.
No reference-dependent segmentation, no climate, no optimization.
"""
import argparse,hashlib,io,json,sys,time
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import numpy as np,pandas as pd,cv2,requests
from PIL import Image
D=Path(__file__).resolve().parent
for x in ['orientation_all','orientation_production','orientation_pose','orientation_validation','outline_ecology','outline_remeasurement','orientation_validity','orientation_blind_evaluation']:
    sys.path.insert(0,str(D.parent/x))
from production import KEY,BOX,unseal
from measure import load_models,tta,validity
from grabcut_trait_pilot import V,segment
from score_blind import stats,paired
SHA={'B':'45f1b48f561b3a6fb2acd6bfe61f0e845199779f85fd099e1de676309f931a7e',
     'F':'7d7554000c1abfbd69884dd6ece3c941dc702aa437802df8bb2ad3bf1c8bb02f'}
METHODS=['A','B','C','D']
FILL=np.array([124,116,104],np.uint8)
def score_mask(im,mask):
    h,w=im.shape[:2]
    m=cv2.resize(mask.astype(np.uint8),(w,h),interpolation=cv2.INTER_NEAREST)
    if min(h,w)<20:return np.zeros_like(m),{'mask_quality':0.}
    lab=cv2.cvtColor(im,cv2.COLOR_BGR2LAB).astype(np.float32)
    bw=max(2,int(round(min(h,w)*.08)));border=np.zeros((h,w),bool)
    border[:bw,:]=border[-bw:,:]=True; border[:,:bw]=border[:,-bw:]=True
    dist=np.linalg.norm(lab-np.median(lab[border],axis=0),axis=2)
    af=float(m.mean());bf=float(np.concatenate([m[0],m[-1],m[:,0],m[:,-1]]).mean())
    cs=float(np.clip((np.median(dist[m.astype(bool)])-np.median(dist[border]))/35,0,1)) if m.any() else 0.
    q=float(np.clip(.45*max(0.,1-abs(af-.42)/.42)+.35*max(0.,1-bf*2.5)+.20*cs,0,1))
    return m,dict(mask_quality=q,foreground_area_fraction=af,foreground_border_fraction=bf,foreground_otsu_threshold=-1.)
def legacy(head,ctx,mask=None):
    old=V.MEASURE.central_foreground
    try:
        if mask is not None:V.MEASURE.central_foreground=lambda im:score_mask(im,mask)
        a=V.orientation_measurement_v2(head,ctx)
        if mask is not None:V.MEASURE.central_foreground=lambda im:score_mask(im,mask[:,::-1].copy())
        b=V.orientation_measurement_v2(cv2.flip(head,1),cv2.flip(ctx,1))
    finally:V.MEASURE.central_foreground=old
    state,_=V.MEASURE.status_orientation(a,b,.65,20.)
    ax=a.get('angle_degrees',np.nan);bx=b.get('angle_degrees',np.nan)
    raw=float(np.mean([ax,bx])) if np.isfinite([ax,bx]).all() else np.nan
    return (raw if state=='usable' else np.nan),raw,state
def inputs(row,im):
    x,y,X,Y=map(float,[row[k] for k in BOX]);dx=X-x;dy=Y-y;w,h=im.size
    if dx<=0 or dy<=0 or x<0 or y<0 or X>w+1 or Y>h+1:raise ValueError('box')
    l=max(0,int(x-.12*dx));t=max(0,int(y-.12*dy))
    head=im.crop((l,t,min(w,int(X+.12*dx)),min(h,int(Y+.12*dy))))
    W,H=head.size
    if min(W,H)<8:raise ValueError('small')
    bb=[int(np.clip(x-l,1,W-3)),int(np.clip(y-t,1,H-3)),int(np.clip(X-l,3,W-1)),int(np.clip(Y-t,3,H-1))]
    ctx=im.crop((max(0,int(x-.6*dx)),max(0,int(y-.6*dy)),min(w,int(X+.6*dx)),min(h,int(Y+.6*dy))))
    buff=io.BytesIO();head.save(buff,'JPEG');buff.seek(0);jpeg=Image.open(buff).convert('RGB')
    return head,jpeg,cv2.cvtColor(np.asarray(ctx),cv2.COLOR_RGB2BGR),bb
def get(row):
    for n in range(3):
        try:
            r=requests.get(row['selected_image_url'],timeout=(8,25),headers={'User-Agent':'Cirsium-photo-research/1.0 (four-way accuracy comparison)'})
            r.raise_for_status();im=Image.open(io.BytesIO(r.content)).convert('RGB');im.load()
            return row,im
        except Exception:
            if n<2:time.sleep(.2*(n+1))
    return row,None
def measure_row(row,im,model,enc,clf):
    z=dict(review_id=row['review_id'],status='download_failed')
    if im is None:return z
    try:head,jpeg,ctx,bb=inputs(row,im)
    except Exception:z['status']='box_failed';return z
    rgb=np.array(head);bgr=cv2.cvtColor(np.array(jpeg),cv2.COLOR_RGB2BGR)
    z['status']='measured';z['width']=head.width;z['height']=head.height
    try:z['A'],z['A_raw'],z['A_status']=legacy(bgr,ctx)
    except Exception:z['A_status']='failed'
    try:
        p,f=validity(enc,clf,head);z['validity_p']=p
        c=tta(model,rgb)['tta_pose'];z['C_raw']=c;z['C']=c if p>=.5 else np.nan
    except Exception:z['C_status']='failed'
    try:
        mask,route=segment(jpeg,bb);z['mask_fraction']=float(mask.mean());z['segmentation_route']=route
        if mask.sum()<20:raise ValueError('empty_mask')
    except Exception:z['mask_status']='failed';return z
    try:z['B'],z['B_raw'],z['B_status']=legacy(bgr,ctx,mask)
    except Exception:z['B_status']='failed'
    try:
        img=rgb.copy();img[~mask]=FILL
        d=tta(model,img)['tta_pose'];z['D_raw']=d;z['D']=d if z.get('validity_p',0)>=.5 else np.nan
    except Exception:z['D_status']='failed'
    return z
def summarise(q):
    ref=q.ref_angle.notna();r=q.loc[ref].copy()
    raw=[m+'_raw' for m in METHODS]
    common=r[r[METHODS].notna().all(1)]
    commonraw=r[r[raw].notna().all(1)]
    res={'n':len(q),'reference_n':len(r),'reference_taxa':r.accepted_key.nunique(),'status':q.status.value_counts().to_dict(),'mask_success':int(q.mask_fraction.notna().sum()),
         'methods':{m:stats(q,m) for m in METHODS+raw},
         'common_n':len(common),'common':{m:stats(common,m) for m in METHODS},
         'raw_common_n':len(commonraw),'raw_common':{m:stats(commonraw,m) for m in raw},
         'paired':{f'{a}_vs_{b}':paired(q,a,b) for a,b in [('A','B'),('C','D'),('A','C'),('A','D'),('B','D')]},
         'no_head':{m:stats(q[q.view.isin(['vegetative','not_head'])],m) for m in METHODS},
         'by_direction':{},'loss':{}}
    for lab,sub in r.groupby('direction',observed=True):res['by_direction'][str(lab)]={m:stats(sub,m) for m in METHODS}
    for m in METHODS:
        e=(r[m]-r.ref_angle).abs().fillna(90.)
        res['loss'][m]=float(e.groupby(r.accepted_key).mean().mean())
    cl=pd.DataFrame({m:(r[m]-r.ref_angle).abs().fillna(90.) for m in METHODS}).groupby(r.accepted_key).mean()
    rng=np.random.default_rng(20261229)
    for compare in ['B','D','A']:
        delta=(cl[compare]-cl.C).to_numpy();boot=rng.choice(delta,size=(10000,len(delta)),replace=True).mean(1)
        res.setdefault('penalized_delta_vs_C',{})[compare]={'delta':float(delta.mean()),'ci95':np.quantile(boot,[.025,.975]).tolist()}
    return res
def main():
    p=argparse.ArgumentParser()
    for k in ('old-roster','fresh-roster','prior','labels-old','labels-fresh','weights','validity-model','out'):p.add_argument('--'+k,type=Path,required=True)
    a=p.parse_args()
    old=unseal(a.old_roster/'blind-review-roster.aesgcm','orientation-blind-review-v1',{k:str for k in KEY})
    fresh=unseal(a.fresh_roster/'fresh-roster.aesgcm','orientation-validity-fresh-v1',{k:str for k in KEY})
    assert len(old)==447 and len(fresh)==360 and not set(old.obs_id)&set(fresh.obs_id) and not set(old.photo_id)&set(fresh.photo_id)
    roster=pd.concat([old,fresh],ignore_index=True)
    obs=unseal(a.prior/'observation-comparisons.aesgcm','orientation-observation-comparisons-v1',{'obs_id':str})
    roster=roster.merge(obs[['obs_id','accepted_key']],on='obs_id',validate='one_to_one')
    labels=[]
    for tag,pth in [('B',a.labels_old),('F',a.labels_fresh)]:
        assert hashlib.sha256(pth.read_bytes()).hexdigest()==SHA[tag]
        q=pd.read_csv(pth);q['panel']=tag
        dx=q.crown_x-q.base_x;dy=q.crown_y-q.base_y
        q['ref_angle']=np.degrees(np.arccos(np.clip(-dy/np.hypot(dx,dy),-1,1)))
        assert q.ref_angle.notna().equals(q.view.isin(['side','oblique']))
        labels.append(q)
    lab=pd.concat(labels,ignore_index=True);assert len(lab)==807 and lab.ref_angle.notna().sum()==157
    model,enc,clf=load_models(a.weights,a.validity_model)
    rows=[]
    with ThreadPoolExecutor(max_workers=8) as pool:
        rr=roster.sort_values('review_id').to_dict('records')
        for off in range(0,len(rr),32):
            for row,im in pool.map(get,rr[off:off+32]):rows.append(measure_row(row,im,model,enc,clf))
            print('actual photo crops processed',len(rows),'/',len(rr),flush=True)
    d=lab.merge(pd.DataFrame(rows),on='review_id',validate='one_to_one').merge(roster[['review_id','accepted_key']],on='review_id',validate='one_to_one')
    assert len(d)==807
    for m in METHODS+[m+'_raw' for m in METHODS]:
        if m not in d:d[m]=np.nan
        assert d[m].dropna().between(0,180).all()
    d['direction']=pd.cut(d.ref_angle,[-1,60,120,181],right=False,labels=['up','lateral','down'])
    result={'definitions':{'A':'existing production signed PCA with confidence/flip gate','B':'A with GrabCut rectangle/seed rescue replacing central mask','C':'frozen TTA organ keypoints + original crop validity >=.5','D':'C with GrabCut foreground and RGB ImageNet mean background; same original crop validity'},
            'reference':'AI blind visual image-plane axis, not human or 3D gravity','labels_sha256':SHA,
            'primary':'F: observation/photo-disjoint fresh panel; taxon-equal mean absolute error with 90-degree missing penalty (predeclared); B panel diagnostic only',
            'panels':{k:summarise(v) for k,v in d.groupby('panel')}}
    result['winner']=min(METHODS,key=lambda m:result['panels']['F']['loss'][m])
    a.out.mkdir(parents=True,exist_ok=True)
    (a.out/'comparison.json').write_text(json.dumps(result,indent=2,allow_nan=False))
    print('PRIMARY_F',json.dumps(result['panels']['F'],allow_nan=False),flush=True)
    print('SECONDARY_B',json.dumps({k:v for k,v in result['panels']['B'].items() if k not in ('methods','common','raw_common','paired','by_direction','no_head')},allow_nan=False),flush=True)
    print('WINNER',result['winner'],flush=True)
if __name__=='__main__':main()
