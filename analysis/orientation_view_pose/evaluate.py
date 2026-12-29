"""Compare frozen rotation-averaged view/visibility models to previous view head.
No retraining or tuning on test labels. Cluster resampling by observation.
Only 2D reference angles; same-head group is visual likely identity, not calibrated pose."""
import sys,json,hashlib,itertools
from pathlib import Path
import numpy as np,torch,cv2
D=Path(__file__).resolve().parent;ROOT=D.parents[1]
from view_gate import encoder,features,probability
sys.path.insert(0,str(ROOT/'analysis/orientation_pose'))
from train_eval import load_samples,reference_angle,legacy_angle,pred,crop_points,rotation,PoseNet
from axis import angle,up_for_roll
from model import VIEWS
torch.set_num_threads(5)
def errstat(a):
    a=np.array(a,float)
    return dict(n=len(a),median=float(np.median(a)) if len(a) else None,mean=float(a.mean()) if len(a) else None,over90=int((a>90).sum()))
def view_name(v):return 'frontal_or_uncertain' if v in ['frontal','uncertain'] else v
def run(samples,model,enc,clf,rot):
    out=[]
    for s in samples:
        r=s['r'];ref=reference_angle(s['k']);view=view_name(r.get('view'))
        for phi in ([0,-30,30] if rot else [0]):
            rgb,box,_=rotation(s['rgb'],s['b'],phi) if phi else (s['rgb'],s['b'],None)
            head,_=crop_points(rgb,box,np.full((3,2),np.nan));kp,mass,vis,p=pred(model,head)
            z=features(enc,head);vp=probability(z,clf['view']);ap=probability(z,clf['axis'])[1]
            a,b=kp[1]-kp[0],kp[1]-kp[2];g=angle(a,b);up=up_for_roll(phi)
            p0=angle(a,up);p1=angle(b,up);pc=angle(legacy_angle(head),up)
            old_view=VIEWS[int(p.argmax())];new_view=VIEWS[int(vp.argmax())]
            old_gate=min(vis[:2])>=.55 and p[2]<.5 and np.linalg.norm(a)/max(head.shape[:2])>=.12
            out.append(dict(photo_id=r['photo_id'],obs_id=r['obs_id'],ordinal=r.get('ordinal'),taxon=r['taxon'],identity=r.get('identity'),condition=r.get('condition'),phi=phi,reference_angle=ref,reference_view=view,
                            old_view=old_view,old_view_p=p.tolist(),new_view=new_view,new_view_p=vp.tolist(),new_reference_p=float(ap),
                            legacy=pc,pose=p0,junction=p1,axis_disagreement=g,kp=kp.tolist(),old_gate=p0 if old_gate else None,
                            old_coherent=p0 if old_view!='frontal_or_uncertain' and g<=30 else None,
                            new_visibility=p0 if ap>=.5 else None,
                            new_coherent=p0 if ap>=.5 and g<=30 else None,
                            new_view_coherent=p0 if new_view!='frontal_or_uncertain' and g<=30 else None))
    return out
def paired(rows,a,b):
    diff={}
    for r in rows:
        if r['reference_angle'] is None or r[a] is None or r[b] is None:continue
        e=lambda k:abs(r[k]-r['reference_angle'])
        diff.setdefault(r['obs_id'],[]).append([e(a),e(b)])
    q=[z for v in diff.values() for z in v];d=np.array([np.mean(np.asarray(v)[:,1]-np.asarray(v)[:,0]) for v in diff.values()])
    rng=np.random.default_rng(20261229);ci=np.quantile(rng.choice(d,(10000,len(d)),replace=True).mean(1),[.025,.975]).tolist() if len(d)>1 else None
    return dict(a=a,b=b,common_n=len(q),n_obs=len(d),a_err=errstat([v[0] for v in q]),b_err=errstat([v[1] for v in q]),delta_obs_weighted=float(d.mean()) if len(d) else None,ci95=ci)
def summary(rows):
    out={}
    for arm,q in [('original',[r for r in rows if r['phi']==0]),('rotated',[r for r in rows if r['phi']!=0])]:
        ref=[r for r in q if r['reference_angle'] is not None];noref=[r for r in q if r['reference_angle'] is None]
        methods=['legacy','pose','junction','old_gate','old_coherent','new_visibility','new_coherent','new_view_coherent']
        classif={}
        for m in ['old_view','new_view']:
            cm=np.array([[sum(r['reference_view']==v and r[m]==p for r in q) for p in VIEWS] for v in VIEWS])
            s=cm.sum(1);classif[m]=dict(confusion=cm.tolist(),accuracy=float(np.trace(cm)/cm.sum()) if cm.sum() else None,macro_recall=float(np.mean(np.diag(cm)[s>0]/s[s>0])) if s.any() else None)
        out[arm]=dict(n=len(q),n_reference=len(ref),n_nonreference=len(noref),n_obs=len({r['obs_id'] for r in q}),view=classif,
                      methods={k:{**errstat([abs(r[k]-r['reference_angle']) for r in ref if r[k] is not None]),'nonreference_admitted':sum(r[k] is not None for r in noref)} for k in methods},
                      paired=[paired(q,*p) for p in [('legacy','pose'),('legacy','junction'),('old_coherent','new_coherent'),('legacy','new_coherent')]])
    return out
def natural_pairs(rows):
    groups={}
    for r in rows:
        if r['phi']==0 and r['identity'] is not None and r['condition']=='natural' and r['reference_angle'] is not None:groups.setdefault((r['obs_id'],r['identity']),[]).append(r)
    pairs=[]
    for k,g in groups.items():
        for a,b in itertools.combinations(g,2):
            # Difference of projected unsigned angles across images may be real perspective effect.
            # Score prediction of its change, not forced angle invariance.
            delta=b['reference_angle']-a['reference_angle'];r=dict(obs_id=k[0],photo_ids=[a['photo_id'],b['photo_id']],reference_delta=delta)
            for m in ['legacy','pose','junction','old_coherent','new_visibility','new_coherent']:
                r[m]=None if a[m] is None or b[m] is None else abs((b[m]-a[m])-delta)
            pairs.append(r)
    return dict(n_pairs=len(pairs),n_obs=len({x['obs_id'] for x in pairs}),pairs=pairs,errors={m:errstat([x[m] for x in pairs if x[m] is not None]) for m in ['legacy','pose','junction','old_coherent','new_visibility','new_coherent']})
def main():
    P=ROOT/'analysis/orientation_pose';enc=encoder();model=PoseNet(pretrained=False);model.load_state_dict(torch.load(P/'pose_model.pt',weights_only=True,map_location='cpu'));model.eval()
    clf=json.loads((D/'view_model.json').read_text())
    specs=[('old_holdout',P/'manifest.json',ROOT/'pose_data/images','holdout',False),('old_confirmation',P/'confirmation_manifest.json',ROOT/'pose_confirm/images','confirmation',False),('fresh_multiview',D/'manifest.json',ROOT/'pose_multiview/images','multiview',True)]
    if (D/'flowering_manifest.json').exists():specs.append(('fresh_flowering',D/'flowering_manifest.json',ROOT/'pose_multiview/images','flowering_new',True))
    combined=[];allout={};groups={}
    for name,manifest,cache,split,rot in specs:
        samples=load_samples(manifest,cache,split);ids={s['r']['obs_id'] for s in samples}
        assert not ids&set(clf['train_observations'])
        assert all(not ids&other for other in groups.values());groups[name]=ids
        rows=run(samples,model,enc,clf,rot);allout[name]=summary(rows);(D/f'{name}_results.json').write_text(json.dumps(rows,indent=2,allow_nan=False))
        if name.startswith('fresh'):combined+=rows
        print(name,len(samples),allout[name]['original'],flush=True)
    allout['combined_fresh']=summary(combined);allout['likely_same_head_natural']=natural_pairs(combined)
    (D/'summary.json').write_text(json.dumps(allout,indent=2,allow_nan=False));print('combined fresh',allout['combined_fresh']['original'],'pairs',allout['likely_same_head_natural'],flush=True)
    (D/'receipt.json').write_text(json.dumps(dict(pose_sha256=hashlib.sha256((P/'pose_model.pt').read_bytes()).hexdigest(),view_sha256=hashlib.sha256((D/'view_model.json').read_bytes()).hexdigest(),observation_counts={k:len(v) for k,v in groups.items()},unknown_absolute_gravity=True),indent=2))
if __name__=='__main__':main()
