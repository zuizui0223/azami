"""Score already-frozen independent labels using frozen validity model on exact crops."""
import argparse,hashlib,json
from pathlib import Path
import numpy as np,pandas as pd
from validity_model import encoder,infer,rgb
LABEL_SHA='7d7554000c1abfbd69884dd6ece3c941dc702aa437802df8bb2ad3bf1c8bb02f'
MODEL_SHA='df031a080c14a82c35a905ab3d2fef0e801fbfbb79f5b7404250defdd6df7cb8'
def main():
    p=argparse.ArgumentParser()
    for k in ['labels','model','crops','out']:p.add_argument('--'+k,type=Path,required=True)
    a=p.parse_args()
    assert hashlib.sha256(a.labels.read_bytes()).hexdigest()==LABEL_SHA
    assert hashlib.sha256(a.model.read_bytes()).hexdigest()==MODEL_SHA
    d=pd.read_csv(a.labels)
    enc=encoder();model=json.loads(a.model.read_text());rows=[]
    for i,r in d.iterrows():
        v,f=infer(enc,model,rgb(a.crops/(r.review_id+'.jpg')))
        rows.append(dict(review_id=r.review_id,validity_p=v,flowering_p=f))
        if (i+1)%60==0:print('fresh embeddings',i+1,flush=True)
    scores=pd.DataFrame(rows);scores.to_csv(a.out/'fresh_scores.csv',index=False)
    d=d.merge(scores,on='review_id',validate='one_to_one')
    d['validity_only']=d.validity_p>=.5;d['flowering_only']=d.validity_only&(d.flowering_p>=.5)
    ref=d.view.isin(['side','oblique']);dx=d.crown_x-d.base_x;dy=d.crown_y-d.base_y
    d['angle']=np.degrees(np.arccos(-dy/np.hypot(dx,dy)))
    d['direction']=pd.cut(d.angle,[-1,60,120,181],right=False,labels=['up','lateral','down'])
    q={'n':len(d),'n_reference':int(ref.sum()),'labels_sha256':LABEL_SHA,'model_sha256':MODEL_SHA,'score_sha256':hashlib.sha256((a.out/'fresh_scores.csv').read_bytes()).hexdigest()}
    def comp(x):return {'n':len(x),**{m:int(x[m].sum()) for m in ['validity_only','flowering_only']}}
    q['reference']=comp(d[ref]);q['definite_no_head']=comp(d[d.view.isin(['vegetative','not_head'])]);q['open_flower']=comp(d[d.view.isin(['side','oblique','frontal'])]);q['by_category']={str(k):comp(x) for k,x in d.groupby('view')};q['by_ref_direction']={str(k):comp(x) for k,x in d.groupby('direction',observed=True)}
    (a.out/'fresh_gate_summary.json').write_text(json.dumps(q,indent=2))
    print(json.dumps(q),flush=True)
if __name__=='__main__':main()
