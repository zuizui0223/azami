"""Two independent organ-validity endpoints, trained only on the used 447-image panel.
Orientation label or visibility not a target. View-dependent failure is evaluated
on a new observation-disjoint panel; no threshold is chosen from that holdout.
"""
import argparse,hashlib,json,sys
from pathlib import Path
import numpy as np,pandas as pd
from PIL import Image
D=Path(__file__).resolve().parent
for root in (D.parent,D.parent/'analysis',Path.cwd()/'analysis'):
    sys.path.insert(0,str(root/'orientation_view_pose'))
from view_gate import encoder,features,fit,probability
STAGES={'side':'flowering','oblique':'flowering','frontal':'flowering',
        'bud':'bud','senescent':'senescent','vegetative':'no_head','not_head':'no_head'}
TRAIN_SHA='45f1b48f561b3a6fb2acd6bfe61f0e845199779f85fd099e1de676309f931a7e'
# Fixed regularization shared with previous view model; threshold not optimized.
THRESHOLD=.5
def rgb(path):return np.array(Image.open(path).convert('RGB'))
def train(a):
    assert hashlib.sha256(a.labels.read_bytes()).hexdigest()==TRAIN_SHA
    d=pd.read_csv(a.labels)
    d['stage']=d.view.map(STAGES)
    d=d[d.stage.notna()].reset_index(drop=True)
    assert len(d)==294
    enc=encoder();X=[]
    for i,r in d.iterrows():
        X.append(features(enc,rgb(a.crops/(r.review_id+'.jpg'))))
        if (i+1)%50==0:print('embedded',i+1,'/',len(d),flush=True)
    X=np.asarray(X)
    y=(d.stage!='no_head').astype(int).to_numpy()
    v=fit(X,y)
    wh=y==1
    y2=(d.loc[wh,'stage']=='flowering').astype(int).to_numpy()
    stage=fit(X[wh],y2)
    model=dict(validity=v,flowering=stage,threshold=THRESHOLD,development_counts=d.stage.value_counts().to_dict(),
        excluded_ambiguous=int(447-len(d)),source_label_sha256=TRAIN_SHA,
        description='Rotation averaged ImageNet ResNet18 features; head vs definite nonhead (all stages) and open flower vs bud/senescent (head only); no axis-angle/view target or cutoff selection; class balanced logistic C=.01.')
    a.model.write_text(json.dumps(model,separators=(',',':')))
    print(json.dumps({k:v for k,v in model.items() if k not in ['validity','flowering']}))
    print('MODEL_SHA256',hashlib.sha256(a.model.read_bytes()).hexdigest())
def infer(enc,model,arr):
    f=features(enc,arr)
    p=float(probability(f,model['validity'])[1]);q=float(probability(f,model['flowering'])[1])
    return p,q
def main():
    p=argparse.ArgumentParser()
    sub=p.add_subparsers(dest='mode',required=True)
    t=sub.add_parser('train')
    for k in ('labels','crops','model'):t.add_argument('--'+k,type=Path,required=True)
    a=p.parse_args();train(a)
if __name__=='__main__':main()
