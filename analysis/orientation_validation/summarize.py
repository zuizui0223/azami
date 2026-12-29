"""Coverage, paired image errors, independent-view assessment and roll ablations.
Rotated copies are clustered by source photo; no ecological outcome selection.
"""
import argparse,json
from pathlib import Path
import numpy as np
METHODS=['legacy_benchmark','legacy_production_gate','legacy_known_roll','anatomy_v2','anatomical_landmark','organ_consensus','organ_view_gate','organ_known_roll','organ_bg_roll']
def err(r,m):return abs(r[m]-r['reference_angle']) if r[m] is not None and r['reference_angle'] is not None else None
def stats(a):
    return {'n':len(a),'median':float(np.median(a)) if a else None,'mean':float(np.mean(a)) if a else None,'within10':float(np.mean(np.array(a)<=10)) if a else None}
def paired(rows,a,b):
    p=[(r,err(r,a),err(r,b)) for r in rows if err(r,a) is not None and err(r,b) is not None]
    by={}
    for r,x,y in p:by.setdefault(r['photo_id'],[]).append(y-x)
    d=np.array([np.mean(v) for v in by.values()])
    ci=None
    if len(d)>=2:
        rng=np.random.default_rng(20261229);ci=np.quantile(np.mean(rng.choice(d,(5000,len(d)),replace=True),axis=1),[.025,.975]).tolist()
    return {'n_cases':len(p),'n_photos':len(by),'a':a,'b':b,'a_errors':stats([x for _,x,y in p]),'b_errors':stats([y for _,x,y in p]),'mean_photo_weighted_b_minus_a':float(d.mean()) if len(d) else None,'bootstrap_95':ci}
def evaluate(rows):
    original=[r for r in rows if r['roll']==0];rotated=[r for r in rows if r['roll']!=0]
    out={}
    pairs=[('legacy_benchmark','anatomy_v2'),('legacy_benchmark','anatomical_landmark'),('legacy_benchmark','organ_consensus'),('legacy_benchmark','organ_view_gate'),('legacy_production_gate','organ_view_gate'),('organ_view_gate','organ_known_roll'),('legacy_benchmark','legacy_known_roll'),('legacy_known_roll','organ_known_roll'),('organ_view_gate','organ_bg_roll')]
    for s,r in [('original',original),('rotated',rotated)]:
        z=[x for x in r if x['reference_angle'] is not None]
        out[s]={'all_cases':len(r),'reference_cases':len(z),'source_photos':len(set(x['photo_id'] for x in r)),
                'methods':{m:stats([err(x,m) for x in z if err(x,m) is not None]) for m in METHODS},
                'paired':[paired(z,*p) for p in pairs],
                'background_hypothesis_count':sum(x['background']['roll'] is not None for x in r),
                'view_counts':{v:sum(x['view']==v for x in r) for v in sorted(set(x['view'] for x in r))}}
    v=[r for r in original if r.get('visual_view') in ['side','oblique','frontal']]
    if v:
        out['visual_view_confusion']={s:{p:sum(x['visual_view']==s and x['view']==p for x in v) for p in ['side_supported','oblique_or_frontal_risk','unassessable']} for s in ['side','oblique','frontal']}
        out['view_error_by_visual_label']={s:{m:stats([err(x,m) for x in v if x['visual_view']==s and err(x,m) is not None]) for m in METHODS} for s in ['side','oblique','frontal']}
    # Differential background roll: compare estimates between original and
    # rotated frame only, modulo 90. Original absolute roll is unknown.
    bg={x['photo_id']:x['background']['roll'] for x in original}
    e=[]
    for r in rotated:
        b=bg[r['photo_id']];c=r['background']['roll']
        if b is not None and c is not None:e.append(abs((c-b-r['roll']+45)%90-45))
    out['background_relative_roll_error']=stats(e)
    return out
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('directory',type=Path);a=p.parse_args();d=a.directory
    z={name:evaluate(json.loads((d/f'{name}_results.json').read_text())) for name in ['development','fresh']}
    (d/'summary.json').write_text(json.dumps(z,indent=2,allow_nan=False));print(json.dumps(z,indent=2,allow_nan=False))
