"""Independent, frozen methods comparison. Raw PCA and exact *reconstructed*
production mirror/confidence gate, and pose visibility+coherence. All use
same manual target box; not detector end-to-end. Angle still image-plane."""
import json,sys,hashlib,csv,math
from pathlib import Path
from collections import defaultdict
import numpy as np,torch,cv2
from scipy.stats import fisher_exact, spearmanr
D=Path(__file__).resolve().parent;ROOT=D.parents[1]
sys.path.insert(0,str(ROOT/'analysis/orientation_view_pose'))
from view_gate import encoder,features,probability
from evaluate import run,errstat,paired
sys.path.insert(0,str(ROOT/'analysis/orientation_pose'))
from train_eval import load_samples,PoseNet,exact_pca,reference_angle,pred
from axis import angle
torch.set_num_threads(5)
METHODS=['legacy','production_reconstructed','pose','old_coherent','new_visibility','new_coherent','tta_pose','tta_gate']
def wilson(k,n):
    if not n:return None
    z=1.959964;p=k/n;den=1+z*z/n;center=(p+z*z/(2*n))/den;hw=z*math.sqrt(p*(1-p)/n+z*z/(4*n*n))/den
    return [max(0,center-hw),min(1,center+hw)]
def med(a):return float(np.median(a)) if len(a) else None
def classify(a):
    if a is None:return 'no_reference'
    if a<60:return 'up_0_60'
    if a<120:return 'lateral_60_120'
    return 'down_120_180'
def stats(rows,all_roster=None):
    nref=[r for r in rows if r['reference_angle'] is not None];nonref=[r for r in rows if r['reference_angle'] is None]
    result=dict(n_sampled=len(all_roster) if all_roster is not None else None,n_localized=len(rows),n_reference=len(nref),n_nonreference=len(nonref))
    result['methods']={}
    for m in METHODS:
        q=[r for r in nref if r[m] is not None];bad=sum(r[m] is not None for r in nonref)
        y=[r['reference_angle'] for r in nref];a=[r['reference_angle'] for r in q];b=[r[m] for r in q]
        r=dict(**errstat([abs(x-y) for x,y in zip(a,b)]),retention=len(q)/len(nref) if nref else None,retention_ci95=wilson(len(q),len(nref)),nonreference_admitted=bad,nonreference_admitted_rate=bad/len(nonref) if nonref else None,ref_all_median=med(y),ref_retained_median=med(a),estimated_retained_median=med(b),signed_error_median=med([y-x for x,y in zip(a,b)]))
        r['selection_median_shift']=med(a)-med(y) if len(a) else None
        r['measurement_median_shift']=med(b)-med(a) if len(a) else None
        r['total_median_shift']=med(b)-med(y) if len(a) else None
        result['methods'][m]=r
    result['paired']=[paired(rows,*p) for p in [('legacy','new_coherent'),('production_reconstructed','new_coherent'),('old_coherent','new_coherent'),('new_coherent','tta_gate'),('pose','tta_pose'),('production_reconstructed','tta_gate')]]
    return result
def inverse_vector(v,k):
    x,y=v
    return np.array([(x,y),(-y,x),(-x,-y),(y,-x)][k],float)
def rotation_consensus(model,head,visibility):
    # Freeze rule before fresh annotations/inference: four right-angle views.
    # Restore vectors to original image axes, not to gravity; circular mean
    # preserves direction and resultant measures orientation instability.
    a=[];b=[]
    for k in range(4):
        kp,*_=pred(model,np.rot90(head,k).copy())
        for arr,vec in [(a,kp[1]-kp[0]),(b,kp[1]-kp[2])]:
            v=inverse_vector(vec,k);norm=np.linalg.norm(v)
            if norm<=1e-6:return dict(tta_pose=None,tta_gate=None,tta_r_base=None,tta_r_junction=None,tta_disagreement=None)
            arr.append(v/norm)
    a=np.mean(a,axis=0);b=np.mean(b,axis=0);ra=float(np.linalg.norm(a));rb=float(np.linalg.norm(b));g=angle(a,b);p=angle(a)
    use=visibility>=.5 and g is not None and g<=30 and min(ra,rb)>=np.cos(np.deg2rad(30))
    return dict(tta_pose=p,tta_gate=p if use else None,tta_r_base=ra,tta_r_junction=rb,tta_disagreement=g)
# Geometry unit check: image-coordinate counterclockwise rotation.
assert all(np.allclose(inverse_vector(v,k),[2,3]) for k,v in enumerate([[2,3],[3,-2],[-2,-3],[-3,2]]))
def main():
    P=ROOT/'analysis/orientation_pose';V=ROOT/'analysis/orientation_view_pose'
    enc=encoder();model=PoseNet(pretrained=False);model.load_state_dict(torch.load(P/'pose_model.pt',weights_only=True,map_location='cpu'));model.eval();clf=json.loads((V/'view_model.json').read_text())
    manifest=json.loads((D/'manifest.json').read_text());ids={r['obs_id'] for r in manifest};assert len(ids)==len(manifest)
    for p in ['analysis/orientation_pose/manifest.json','analysis/orientation_pose/confirmation_manifest.json','analysis/orientation_validation/fresh_manifest.json','analysis/outline_ecology/anatomy_v2_independent/manifest.json','analysis/orientation_view_pose/roster.json','analysis/orientation_view_pose/flowering_roster.json']:
        assert not ids&{r['obs_id'] for r in json.loads((ROOT/p).read_text())}
    samples=load_samples(D/'manifest.json',ROOT/'pose_bias/images','species_bias');rows=run(samples,model,enc,clf,False)
    m={r['obs_id']:r for r in manifest}
    for r,s in zip(rows,samples):
        assert r['obs_id']==s['r']['obs_id']
        meta=m[r['obs_id']];r.update(target_taxon=meta['target_taxon'],literature_state=meta['literature_state'],frame=meta['frame'],direction=classify(r['reference_angle']))
        x,y,X,Y=s['b'];rgb=s['rgb'];dx,dy=X-x,Y-y;h,w=rgb.shape[:2]
        ctx=cv2.cvtColor(rgb[max(0,int(y-.6*dy)):min(h,int(Y+.6*dy)),max(0,int(x-.6*dx)):min(w,int(X+.6*dx))],cv2.COLOR_RGB2BGR)
        head=cv2.cvtColor(s['head'],cv2.COLOR_RGB2BGR);v,status=exact_pca(head,ctx)
        r.update(production_reconstructed=v,production_status=status,**rotation_consensus(model,s['head'],r['new_reference_p']))
    out=dict(all=stats(rows,manifest))
    for field,values in [('target_taxon',list(dict.fromkeys(r['target_taxon'] for r in manifest))),('literature_state',['nodding','upright','focal_unclassified']),('frame',['flowering_annotated','research_grade_all']),('direction',['up_0_60','lateral_60_120','down_120_180','no_reference']),('reference_view',['side','oblique','frontal_or_uncertain']),('condition',['natural','held','uncertain'])]:
        out[field]={k:stats([r for r in rows if r.get(field)==k],[r for r in manifest if r.get(field)==k] if field in ['target_taxon','literature_state','frame'] else None) for k in values}
    # Common ≥3-photo reference + ≥3 retained species; do not alter group membership by which has favorable agreement.
    tax=out['target_taxon'];eligible=[k for k,v in tax.items() if v['n_reference']>=3 and v['methods']['new_coherent']['n']>=3 and v['methods']['production_reconstructed']['n']>=3 and v['methods']['legacy']['n']>=3]
    out['species_common_min3']={'taxa':eligible,'n':len(eligible),'methods':{}}
    for mtd in METHODS:
        # Restrict to same eligible taxa, report n if any method lacking.
        keys=[k for k in eligible if tax[k]['methods'][mtd]['n']>=3]
        shifts=[tax[k]['methods'][mtd] for k in keys]
        out['species_common_min3']['methods'][mtd]=dict(n=len(keys),median_abs_selection_shift=med([abs(x['selection_median_shift']) for x in shifts]),median_abs_measurement_shift=med([abs(x['measurement_median_shift']) for x in shifts]),median_abs_total_shift=med([abs(x['total_median_shift']) for x in shifts]),worst_abs_total_shift=max([abs(x['total_median_shift']) for x in shifts],default=None))
    # predeclared direction-specific retention and Fisher tests, descriptive only
    direction=out['direction'];a,b=direction['up_0_60'],direction['down_120_180'];comparisons={}
    for mtd in ['legacy','production_reconstructed','new_coherent','tta_gate']:
        n=a['n_reference'];q=b['n_reference'];k=a['methods'][mtd]['n'];l=b['methods'][mtd]['n']
        comparisons[mtd]=dict(up=[k,n],down=[l,q],down_minus_up=l/q-k/n if n and q else None,fisher_two_sided=float(fisher_exact([[k,n-k],[l,q-l]])[1]) if n and q else None)
    out['direction_up_down']=comparisons
    # Species-level botanical description ordering, matched taxa with minimum 3 ref and 3 accepted per method.
    out['literature_ordering']={}
    for mtd in ['manual_reference','legacy','production_reconstructed','new_coherent','tta_gate']:
        keys=[k for k,v in tax.items() if v['n_reference']>=3 and (mtd=='manual_reference' or v['methods'][mtd]['n']>=3)]
        values={k:tax[k]['methods']['new_coherent']['ref_all_median'] if mtd=='manual_reference' else tax[k]['methods'][mtd]['estimated_retained_median'] for k in keys}
        states={k:next(r['literature_state'] for r in manifest if r['target_taxon']==k) for k in keys}
        a=[v for k,v in values.items() if states[k]=='nodding'];b=[v for k,v in values.items() if states[k]=='upright']
        out['literature_ordering'][mtd]=dict(n_nodding=len(a),n_upright=len(b),nodding_median=med(a),upright_median=med(b),difference=med(a)-med(b) if a and b else None,ordering=float(np.mean([float(x>y)+.5*float(x==y) for x in a for y in b])) if a and b else None,taxon_medians=values)
    (D/'results.json').write_text(json.dumps(rows,indent=2,allow_nan=False));(D/'summary.json').write_text(json.dumps(out,indent=2,allow_nan=False))
    (D/'receipt.json').write_text(json.dumps(dict(pose_sha256=hashlib.sha256((P/'pose_model.pt').read_bytes()).hexdigest(),view_sha256=hashlib.sha256((V/'view_model.json').read_bytes()).hexdigest(),manifest_sha256=hashlib.sha256((D/'manifest.json').read_bytes()).hexdigest(),n_roster=len(manifest),n_localized=len(rows),n_reference=out['all']['n_reference'],angle_definition='image-plane inclination, 0 up 180 down; no natural gravity correction'),indent=2))
    print(json.dumps({k:out[k] for k in ['all','direction_up_down','species_common_min3','literature_ordering']},indent=2,allow_nan=False))
if __name__=='__main__':main()
