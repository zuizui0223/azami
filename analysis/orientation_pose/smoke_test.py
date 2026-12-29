"""Geometric and split integrity checks; no real-photo results used."""
import json,sys
from pathlib import Path
import numpy as np
import torch
from model import PoseNet,transform,target,decode,tensor,SIZE
D=Path(__file__).resolve().parent
ROOT=D.parents[1]
m=json.loads((D/'manifest.json').read_text())
assert len(m)==108 and len({r['obs_id'] for r in m})==108
old=json.loads((ROOT/'analysis/orientation_validation/fresh_manifest.json').read_text())
assert not {r['obs_id'] for r in m}&{r['obs_id'] for r in old}
assert all(r['bbox_normalized'] is None or all(p is None or all(a<=v<=b for a,v,b in zip(r['bbox_normalized'][:2],p,r['bbox_normalized'][2:])) for p in r['keypoints']) for r in m)
im=np.zeros((80,120,3),np.uint8);kp=np.array([[60,65],[60,15],[60,40]],float)
for a in [0,30,-30,90,180]:
    img,k,v,A=transform(im,kp,rotation=a)
    assert v.all()
    inv=np.linalg.inv(np.vstack([A,[0,0,1]]))
    back=k@inv[:2,:2].T+inv[:2,2]
    assert np.max(np.abs(back-kp))<1e-4
    assert target(k,v).shape==(3,32,32)
torch.set_num_threads(2)
net=PoseNet(pretrained=False);net.eval()
with torch.inference_mode():
    h,y,v=net(tensor(img)[None]);p,conf=decode(h)
assert h.shape==(1,3,32,32) and y.shape==(1,3) and v.shape==(1,3)
assert p.shape==(1,3,2) and conf.shape==(1,3)
print('split, landmark bounds, affine inverse and model tensor shapes: PASS')
