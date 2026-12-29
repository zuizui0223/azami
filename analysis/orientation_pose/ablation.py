"""Post-hoc diagnostic: which of the three predicted landmarks causes errors?
Not a prospectively validated replacement.
"""
import json,sys
from pathlib import Path
import numpy as np
from summarize import stats,paired,error
D=Path(__file__).resolve().parent
def unit(v):return v/max(np.linalg.norm(v),1e-12)
def ang(a,b=(0,-1)):return float(np.degrees(np.arccos(np.clip(unit(np.asarray(a))@unit(np.asarray(b)),-1,1))))
def process(rows):
    for r in rows:
        k=np.asarray(r['kp']);base,crown,junc=k
        v0=crown-base;v1=crown-junc;v2=junc-base
        phi=np.radians(r['phi']);up=(np.sin(phi),-np.cos(phi))
        r['junction_axis']=ang(v1)
        r['junction_corrected']=ang(v1,up)
        r['base_junction']=ang(v2)
        r['axis_disagreement']=ang(v0,v1)
        r['strict_view_axis']=r['pose'] if r['view_pred']!='frontal_or_uncertain' else None
        r['coherent_axis']=r['pose'] if r['axis_disagreement']<=30 and r['view_pred']!='frontal_or_uncertain' else None
        r['coherent_junction_axis']=r['junction_axis'] if r['axis_disagreement']<=30 and r['view_pred']!='frontal_or_uncertain' else None
        r['junction_view_axis']=r['junction_axis'] if r['view_pred']!='frontal_or_uncertain' else None
    out={}
    methods=['legacy','pose','junction_axis','base_junction','strict_view_axis','coherent_axis','coherent_junction_axis','junction_view_axis','legacy_corrected','pose_corrected','junction_corrected']
    for stage,Q in [('original',[r for r in rows if r['phi']==0]),('rotated',[r for r in rows if r['phi']!=0])]:
        q=[r for r in Q if r['reference_angle'] is not None]
        out[stage]=dict(n_ref=len(q),n_nonref=len(Q)-len(q),methods={k:stats([error(r,k) for r in q if error(r,k) is not None]) for k in methods},nonreference_finite={k:sum(r[k] is not None for r in Q if r['reference_angle'] is None) for k in methods},paired=[paired(q,*p) for p in [('pose','junction_axis'),('legacy','junction_axis'),('legacy','coherent_axis'),('legacy','coherent_junction_axis'),('legacy_corrected','junction_corrected')]])
    return out
if __name__=='__main__':
    out={n:process(json.loads((D/f'{n}_results.json').read_text())) for n in ['holdout','challenge']}
    (D/'ablation.json').write_text(json.dumps(out,indent=2))
    print(json.dumps(out,indent=2))
