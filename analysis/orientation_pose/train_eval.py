"""Train fixed supervised direct landmark model on independent annotations.
Run only once with fixed split/epochs. No model selection on either challenge.
"""
import argparse,hashlib,io,json,math,sys,time
from pathlib import Path
import numpy as np
import torch
import cv2
from PIL import Image,ImageOps
from torch.utils.data import Dataset,DataLoader
from model import PoseNet,VIEWS,transform,tensor,target,loss,decode,SIZE
ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT/'analysis/orientation_validation'))
from run import crop,orig_ref,rotation,exact_pca
from axis import angle,up_for_roll
from grabcut_trait_pilot import V,measures
cv2.setNumThreads(1)
def photo(r,cache):
    data=(cache/f"{r['photo_id']}.jpg").read_bytes()
    assert hashlib.sha256(data).hexdigest()==r['sha256'],r['photo_id']
    return np.asarray(ImageOps.exif_transpose(Image.open(io.BytesIO(data))).convert('RGB')).copy()
def box_ref(r,rgb):
    h,w=rgb.shape[:2]
    b=np.asarray(np.asarray(r['bbox_normalized'])*[w,h,w,h],int)
    if 'keypoints' in r:
        k=np.asarray([p if p is not None else [np.nan,np.nan] for p in r['keypoints']],np.float32)*[w,h]
    else:
        _,ref=orig_ref(r,w,h); k=np.vstack([ref, [np.nan,np.nan]]) if ref is not None else np.full((3,2),np.nan)
    return b,k
def crop_points(rgb,b,k):
    img=Image.fromarray(rgb);head,_=crop(img,b);dx,dy=b[2:]-b[:2];l=max(0,int(b[0]-.12*dx));t=max(0,int(b[1]-.12*dy))
    return np.asarray(head).copy(),k-[l,t]
def load_samples(manifest,cache,split=None,old=False):
    samples=[]
    for r in json.loads(manifest.read_text()):
        if r.get('bbox_normalized') is None or (split and r.get('split')!=split):continue
        rgb=photo(r,cache);b,k=box_ref(r,rgb);head,k0=crop_points(rgb,b,k)
        if old and not np.isfinite(k0[:2]).all():continue
        view=-1 if old else (VIEWS.index(r['view']) if r.get('view') in VIEWS else -1)
        samples.append(dict(r=r,rgb=rgb,b=b,k=k,head=head,k0=k0,view=view))
    return samples
class Train(Dataset):
    def __init__(self,samples,seed=20261229):
        self.samples=samples;self.rng=np.random.default_rng(seed)
    def __len__(self):return 4*len(self.samples)
    def __getitem__(self,i):
        s=self.samples[i%len(self.samples)];im,k,v,_=transform(s['head'],s['k0'],True,self.rng)
        return tensor(im),target(k,v),torch.from_numpy(v.astype(np.float32)),s['view']
def train(samples,out,epochs):
    torch.manual_seed(20261229);np.random.seed(20261229)
    model=PoseNet();opt=torch.optim.AdamW([p for p in model.parameters() if p.requires_grad],lr=.0015,weight_decay=.001)
    ds=Train(samples);g=torch.Generator().manual_seed(20261229);dl=DataLoader(ds,batch_size=16,shuffle=True,generator=g,num_workers=0)
    sch=torch.optim.lr_scheduler.CosineAnnealingLR(opt,T_max=epochs,eta_min=.0002)
    log=[];t=time.monotonic()
    for e in range(epochs):
        model.train();model.encoder_eval()
        l=[]
        for x,hm,v,y in dl:
            opt.zero_grad();z=model(x);ll=loss(z,hm,v,y);ll.backward();torch.nn.utils.clip_grad_norm_(model.parameters(),5.);opt.step();l.append(float(ll))
        sch.step();log.append(dict(epoch=e+1,loss=float(np.mean(l))))
        print('epoch',e+1,'loss',round(log[-1]['loss'],4),'seconds',round(time.monotonic()-t),flush=True)
    torch.save(model.state_dict(),out/'pose_model.pt')
    (out/'training_log.json').write_text(json.dumps(log,indent=2))
    return model
def legacy_angle(head):
    bgr=cv2.cvtColor(head,cv2.COLOR_RGB2BGR);m,_=V.MEASURE.central_foreground(bgr);return measures(bgr,m.astype(bool))['axis']
def pred(model,head):
    img,_,_,A=transform(head,np.full((3,2),np.nan))
    with torch.inference_mode():
        h,v,vis=model(tensor(img)[None]);k,m=decode(h);v=v.softmax(-1)[0].cpu().numpy();vis=vis.sigmoid()[0].cpu().numpy()
    k=k[0].cpu().numpy();mass=m[0].cpu().numpy()
    inv=cv2.invertAffineTransform(A);k0=k@inv[:,:2].T+inv[:,2]
    return k0,mass,vis,v
def reference_angle(k):
    return angle(k[1]-k[0]) if np.isfinite(k[:2]).all() else None
def eval_set(model,samples,name,out):
    model.eval();rows=[]
    for s in samples:
        r=s['r'];rgb=s['rgb'];b=s['b'];k=s['k'];ref=reference_angle(k)
        for phi in (0,-30,-15,15,30):
            im,bb,_=rotation(rgb,b,phi) if phi else (rgb,b,None)
            head,_=crop_points(im,bb,np.full((3,2),np.nan))
            kp,mass,vis,view=pred(model,head);axis=kp[1]-kp[0];raw=angle(axis)
            # Predeclared physical visibility: no axis where inferred base hidden or
            # frontal probability dominates. No threshold tuning from evaluation.
            length=float(np.linalg.norm(axis)/max(head.shape[:2]))
            eligible=bool(min(vis[:2])>=.55 and view[2]<.50 and length>=.12)
            legacy=legacy_angle(head)
            # exact reconstructed confidence/mirror gate matching prior experiment.
            x,y,X,Y=bb;dx=X-x;dy=Y-y;hh,ww=im.shape[:2]
            ctx=cv2.cvtColor(im[max(0,int(y-.6*dy)):min(hh,int(Y+.6*dy)),max(0,int(x-.6*dx)):min(ww,int(X+.6*dx))],cv2.COLOR_RGB2BGR)
            exact,status=exact_pca(cv2.cvtColor(head,cv2.COLOR_RGB2BGR),ctx)
            row=dict(photo_id=r['photo_id'],obs_id=r['obs_id'],taxon=r['taxon'],ordinal=r.get('ordinal'),reference_angle=ref,visual_view=r.get('view'),phi=phi,legacy=angle(legacy),legacy_corrected=angle(legacy,up_for_roll(phi)),legacy_gate=exact,legacy_status=status,pose=raw,pose_corrected=angle(axis,up_for_roll(phi)),view_gate=raw if eligible else None,view_gate_corrected=angle(axis,up_for_roll(phi)) if eligible else None,kp=kp.tolist(),mass=mass.tolist(),visibility=vis.tolist(),view_probability=view.tolist(),view_pred=VIEWS[int(view.argmax())],axis_length=length)
            if phi==0:
                _,ref0=crop_points(rgb,b,k)
                row['reference_keypoints']=[[float(v) for v in p] if np.isfinite(p).all() else None for p in ref0]
                row['keypoint_error_normalized']=[float(np.linalg.norm(p-q)/max(head.shape[:2])) if np.isfinite(q).all() else None for p,q in zip(kp,ref0)]
            rows.append(row)
        print(name,r['photo_id'],'ref',ref,'pose',round(rows[-5]['pose'],1),'view',rows[-5]['view_pred'],flush=True)
    (out/f'{name}_results.json').write_text(json.dumps(rows,indent=2,allow_nan=False))
    return rows
def main():
    p=argparse.ArgumentParser();p.add_argument('--epochs',type=int,default=20);p.add_argument('--threads',type=int,default=5);p.add_argument('--eval-only',action='store_true');a=p.parse_args()
    torch.set_num_threads(a.threads);torch.set_num_interop_threads(1)
    out=ROOT/'analysis/orientation_pose';m=out/'manifest.json';cache=ROOT/'pose_data/images'
    trainnew=load_samples(m,cache,'train');holdout=load_samples(m,cache,'holdout')
    dev=load_samples(ROOT/'analysis/outline_ecology/anatomy_v2_independent/manifest.json',ROOT/'photos',old=True)
    challenge=load_samples(ROOT/'analysis/orientation_validation/fresh_manifest.json',ROOT/'flower',old=False)
    # Prior challenge has view categories side/oblique/frontal; not used for training.
    trainset=trainnew+dev
    nsets=[{s['r']['obs_id'] for s in q} for q in [trainset,holdout,challenge]]
    assert all(not nsets[i]&nsets[j] for i in range(3) for j in range(i+1,3))
    info=dict(train_new=len(trainnew),train_legacy=len(dev),train_total=len(trainset),holdout=len(holdout),historical_challenge=len(challenge),
              train_axes=sum(reference_angle(s['k']) is not None for s in trainset),holdout_axes=sum(reference_angle(s['k']) is not None for s in holdout),challenge_axes=sum(reference_angle(s['k']) is not None for s in challenge),
              train_junction=int(sum(np.isfinite(s['k'][2]).all() for s in trainset)),epochs=a.epochs,seed=20261229)
    print(info,flush=True);(out/'run_receipt.json').write_text(json.dumps(info,indent=2))
    if a.eval_only:model=PoseNet(pretrained=False);model.load_state_dict(torch.load(out/'pose_model.pt',map_location='cpu',weights_only=True))
    else:model=train(trainset,out,a.epochs)
    eval_set(model,holdout,'holdout',out);eval_set(model,challenge,'challenge',out)
if __name__=='__main__':main()
