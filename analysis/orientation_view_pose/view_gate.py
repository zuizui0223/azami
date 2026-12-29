"""Frozen photo-view classifier, independently evaluated, with no roll claim.
Training only previous train partition. Four right-angle rotations averaged;
fixed regularization and thresholds; outcome is visibility of reference axis."""
import json,sys,hashlib
from pathlib import Path
import numpy as np,torch
from torchvision.models import resnet18,ResNet18_Weights
from sklearn.preprocessing import StandardScaler
from sklearn.linear_model import LogisticRegression
D=Path(__file__).resolve().parent;ROOT=D.parents[1]
sys.path.insert(0,str(ROOT/'analysis/orientation_pose'))
from model import transform,tensor,VIEWS
from train_eval import load_samples, reference_angle
torch.set_num_threads(5)
def encoder():
    model=resnet18(weights=ResNet18_Weights.DEFAULT)
    model.eval()
    return model
def features(model,head):
    im,_,_,_=transform(head,np.full((3,2),np.nan))
    t=torch.stack([tensor(np.rot90(im,k).copy()) for k in range(4)])
    with torch.inference_mode():
        a=model.layer1(model.maxpool(model.relu(model.bn1(model.conv1(t)))))
        b=model.layer2(a);c=model.layer3(b);d=model.layer4(c)
        z=torch.cat([c.mean((-2,-1)),c.amax((-2,-1)),d.mean((-2,-1)),d.amax((-2,-1))],1).mean(0)
    return z.numpy().astype(float)
def fit(x,y):
    scale=StandardScaler().fit(x);clf=LogisticRegression(C=.01,class_weight='balanced',max_iter=2000,random_state=20261229).fit(scale.transform(x),y)
    return dict(mean=scale.mean_.tolist(),scale=scale.scale_.tolist(),coef=clf.coef_.tolist(),intercept=clf.intercept_.tolist(),classes=clf.classes_.tolist())
def probability(f,p):
    z=np.asarray(p['coef'])@((f-np.asarray(p['mean']))/np.asarray(p['scale']))+p['intercept']
    if len(z)==1:
        v=1/(1+np.exp(-np.clip(z[0],-100,100)));return np.array([1-v,v])
    z=z-z.max();e=np.exp(z);return e/e.sum()
def main():
    samples=load_samples(ROOT/'analysis/orientation_pose/manifest.json',ROOT/'pose_data/images','train')
    model=encoder();x=np.asarray([features(model,s['head']) for s in samples])
    y=np.array([s['view'] for s in samples]);v=np.array([reference_angle(s['k']) is not None for s in samples],int)
    assert len(x)==47 and set(y)=={0,1,2}
    coef=dict(view=fit(x,y),axis=fit(x,v),train_observations=[s['r']['obs_id'] for s in samples],class_counts=np.bincount(y).tolist(),reference_counts=np.bincount(v).tolist(),gate_probability=.5,coherence_deg=30,C=.01,feature='rotation-averaged 0/90/180/270 pooled ImageNet ResNet18 layer3/4 mean and max; no pose training or test labels used')
    p=D/'view_model.json';p.write_text(json.dumps(coef,separators=(',',':')))
    print('frozen classifier',len(x),x.shape,'view counts',coef['class_counts'],'axis counts',coef['reference_counts'],'sha256',hashlib.sha256(p.read_bytes()).hexdigest())
if __name__=='__main__':main()
