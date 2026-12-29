"""Secondary previously characterized multiview sets, testing frozen TTA and
observation-level availability. Multiple photos can contain distinct heads;
observation medians are image-plane proxies, not physically invariant angles.
No use of these results to change frozen quality thresholds."""
import json,sys
from pathlib import Path
from collections import defaultdict
import numpy as np,torch
D=Path(__file__).resolve().parent;ROOT=D.parents[1]
from audit import rotation_consensus,errstat,paired,med
from train_eval import load_samples,PoseNet,exact_pca
import cv2
torch.set_num_threads(5)
def main():
    P=ROOT/'analysis/orientation_pose';V=ROOT/'analysis/orientation_view_pose'
    model=PoseNet(pretrained=False);model.load_state_dict(torch.load(P/'pose_model.pt',weights_only=True,map_location='cpu'));model.eval()
    rows=[];all_roster=[]
    for name,manifest,split in [('fresh_multiview','manifest.json','multiview'),('fresh_flowering','flowering_manifest.json','flowering_new')]:
        m=json.loads((V/manifest).read_text());all_roster+=m
        source={r['photo_id']:r for r in json.loads((V/f'{name}_results.json').read_text()) if r['phi']==0}
        samples=load_samples(V/manifest,ROOT/'pose_multiview/images',split)
        for s in samples:
            q=dict(source[s['r']['photo_id']]);q['photo_slot']=s['r']['photo_slot']
            q.update(rotation_consensus(model,s['head'],q['new_reference_p']))
            x,y,X,Y=s['b'];rgb=s['rgb'];dx,dy=X-x,Y-y;h,w=rgb.shape[:2]
            ctx=cv2.cvtColor(rgb[max(0,int(y-.6*dy)):min(h,int(Y+.6*dy)),max(0,int(x-.6*dx)):min(w,int(X+.6*dx))],cv2.COLOR_RGB2BGR)
            v,status=exact_pca(cv2.cvtColor(s['head'],cv2.COLOR_RGB2BGR),ctx);q.update(production_reconstructed=v,production_status=status);rows.append(q)
    methods=['legacy','production_reconstructed','pose','old_coherent','new_coherent','tta_pose','tta_gate']
    groups={r['obs_id']:[] for r in all_roster}
    for r in rows:groups[r['obs_id']].append(r)
    base={o:med([r['reference_angle'] for r in g if r['reference_angle'] is not None]) for o,g in groups.items()}
    den=sum(x is not None for x in base.values())
    out=dict(n_observations=len(groups),n_localized_obs=sum(bool(g) for g in groups.values()),n_reference_obs=den,n_without_reference_obs=len(groups)-den,n_ref_photos=sum(r['reference_angle'] is not None for r in rows), methods={})
    for m in methods:
        out['methods'][m]={}
        for arm in ['first_photo_only','all_photos']:
            valid_count=0;false_only=0;false_no_ref=0;n_est=0;contam=0;err=[];detail=[]
            for o,g in groups.items():
                q=[r for r in g if r[m] is not None and (arm=='all_photos' or r['photo_slot']==1)]
                if not q:continue
                n_est+=1;rval=[r for r in q if r['reference_angle'] is not None]
                if base[o] is None:false_no_ref+=1
                elif not rval:false_only+=1
                else:
                    valid_count+=1;contam+=int(len(rval)<len(q));estimate=med([r[m] for r in q]);e=abs(estimate-base[o]);err.append(e)
                    detail.append(dict(obs_id=o,estimate=estimate,reference_all_median=base[o],n_accepted=len(q),n_reference_accepted=len(rval),abs_error=e))
            out['methods'][m][arm]=dict(n_any_output=n_est,valid_observation_coverage=valid_count,valid_denominator=den,false_only_ref_observation=false_only,false_no_ref_observation=false_no_ref,contaminated_valid_observations=contam,errors=errstat(err),details=detail)
    out['photo_paired']=[paired(rows,*p) for p in [('pose','tta_pose'),('new_coherent','tta_gate'),('production_reconstructed','tta_gate')]]
    out['photo_results']={m:{**errstat([abs(r[m]-r['reference_angle']) for r in rows if r['reference_angle'] is not None and r[m] is not None]),'nonreference_admitted':sum(r[m] is not None for r in rows if r['reference_angle'] is None)} for m in methods}
    (D/'multiphoto_results.json').write_text(json.dumps(rows,indent=2,allow_nan=False));(D/'multiphoto_summary.json').write_text(json.dumps(out,indent=2,allow_nan=False));print({k:v for k,v in out.items() if k!='methods'})
    for m,a in out['methods'].items():print(m,{k:{j:v for j,v in q.items() if j!='details'} for k,q in a.items()})
if __name__=='__main__':main()
