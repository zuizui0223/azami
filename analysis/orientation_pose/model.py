"""Cirsium direct keypoint model. Compact spatial network with ImageNet ResNet18
features at stride 4/8; 3 landmarks and image-view class. No gravity inference.
"""
import math
import numpy as np
import cv2
import torch
from torch import nn
import torch.nn.functional as F
from torchvision.models import resnet18,ResNet18_Weights

SIZE=128
HEAT=32
VIEWS=['side','oblique','frontal_or_uncertain']
MEAN=np.array([.485,.456,.406],np.float32)
STD=np.array([.229,.224,.225],np.float32)
class PoseNet(nn.Module):
    def __init__(self,pretrained=True):
        super().__init__()
        m=resnet18(weights=ResNet18_Weights.DEFAULT if pretrained else None)
        self.stem=nn.Sequential(m.conv1,m.bn1,m.relu,m.maxpool,m.layer1)
        self.low=m.layer2
        self.high=m.layer3
        self.decode=nn.Sequential(nn.Conv2d(64+128+256,96,3,padding=1),nn.GroupNorm(8,96),nn.SiLU(),nn.Conv2d(96,48,3,padding=1),nn.GroupNorm(8,48),nn.SiLU(),nn.Conv2d(48,3,1))
        self.view=nn.Sequential(nn.AdaptiveAvgPool2d(1),nn.Flatten(),nn.Linear(256,64),nn.ReLU(),nn.Dropout(.15),nn.Linear(64,3))
        self.visibility=nn.Sequential(nn.AdaptiveAvgPool2d(1),nn.Flatten(),nn.Linear(256,3))
        self.freeze()
    def freeze(self):
        for mod in [self.stem,self.low,self.high]:
            for p in mod.parameters():p.requires_grad_(False)
    def encoder_eval(self):
        self.stem.eval();self.low.eval();self.high.eval()
    def forward(self,x):
        a=self.stem(x);b=self.low(a);c=self.high(b)
        z=torch.cat([a,F.interpolate(b,size=a.shape[-2:],mode='bilinear',align_corners=False),F.interpolate(c,size=a.shape[-2:],mode='bilinear',align_corners=False)],1)
        return self.decode(z),self.view(c),self.visibility(c)

def transform(rgb,kp,augment=False,rng=None,rotation=0.):
    """One geometry transform from original crop coordinates, preserving aspect."""
    if rng is None:rng=np.random.default_rng(0)
    h,w=rgb.shape[:2]
    sc=(SIZE*.84)/max(w,h)
    A=cv2.getRotationMatrix2D((w/2,h/2),rotation,sc)
    A[:,2]+=np.array([SIZE/2-w/2,SIZE/2-h/2])
    if augment:
        phi=float(rng.uniform(-180,180));zoom=float(rng.uniform(.85,1.05))
        A=cv2.getRotationMatrix2D((w/2,h/2),phi,sc*zoom)
        A[:,2]+=np.array([SIZE/2-w/2,SIZE/2-h/2])+rng.uniform(-4,4,2)
    x=cv2.warpAffine(rgb,A,(SIZE,SIZE),flags=cv2.INTER_LINEAR,borderMode=cv2.BORDER_REFLECT_101)
    k=np.asarray(kp,np.float32).copy()
    valid=np.isfinite(k).all(axis=-1)
    k[valid]=k[valid]@A[:,:2].T+A[:,2]
    if augment and rng.random()<.5:
        x=x[:,::-1].copy();k[valid,0]=SIZE-1-k[valid,0]
    if augment:
        x=np.clip(x.astype(np.float32)*rng.uniform(.8,1.22)+rng.uniform(-10,10),0,255).astype(np.uint8)
        g=rng.uniform(.88,1.12,(1,1,3));x=np.clip(x*g,0,255).astype(np.uint8)
        if rng.random()<.10:x=cv2.GaussianBlur(x,(3,3),.7)
    valid &= (k[:,0]>=0)&(k[:,0]<SIZE)&(k[:,1]>=0)&(k[:,1]<SIZE)
    k[~valid]=np.nan
    return x,k,valid,A

def tensor(im):
    return torch.from_numpy(((im.astype(np.float32)/255-MEAN)/STD).transpose(2,0,1).copy())

def target(kp,valid):
    y,x=np.mgrid[0:HEAT,0:HEAT].astype(np.float32)
    h=np.zeros((3,HEAT,HEAT),np.float32)
    for i in range(3):
        if not valid[i]:continue
        px,py=kp[i]*HEAT/SIZE-.5
        a=np.exp(-((x-px)**2+(y-py)**2)/(2*1.2**2))
        h[i]=a/a.sum()
    return torch.from_numpy(h)

def loss(pred,hm,valid,view):
    logits,views,vis=pred
    p=F.log_softmax(logits.flatten(2),dim=-1)
    kl=-(hm.flatten(2)*p).sum(-1)
    kp=(kl*valid).sum()/valid.sum().clamp(min=1)
    known=view>=0
    vl=F.cross_entropy(views[known],view[known]) if known.any() else views.sum()*0.
    vv=F.binary_cross_entropy_with_logits(vis,valid.float())
    return kp+.30*vl+.15*vv

def decode(logits):
    p=F.softmax(logits.flatten(2),dim=-1).reshape(-1,3,HEAT,HEAT)
    # local soft-argmax around maximum; robust to a distant spurious peak
    idx=p.flatten(2).argmax(-1);ix=(idx%HEAT)[...,None,None];iy=(idx//HEAT)[...,None,None]
    yy,xx=torch.meshgrid(torch.arange(HEAT,device=p.device),torch.arange(HEAT,device=p.device),indexing='ij')
    local=((xx-ix).abs()<=2)&((yy-iy).abs()<=2)
    mass=(p*local).sum((-1,-2));p0=p*local/mass[...,None,None].clamp(min=1e-6)
    X=(p0*xx).sum((-1,-2));Y=(p0*yy).sum((-1,-2))
    return (torch.stack([X,Y],-1)+.5)*SIZE/HEAT,mass
