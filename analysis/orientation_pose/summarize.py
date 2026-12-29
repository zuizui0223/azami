"""Compare fixed pose model to historical angle/PCA with source-photo clustering."""
import json,sys
from pathlib import Path
import numpy as np
D=Path(__file__).resolve().parent
METHODS=['legacy','legacy_gate','pose','view_gate','legacy_corrected','pose_corrected','view_gate_corrected']
def stats(e):
    e=np.asarray(e,dtype=float)
    if not len(e):return dict(n=0,median=None,mean=None,within10=None,over90=None)
    return dict(n=len(e),median=float(np.median(e)),mean=float(e.mean()),within10=float((e<=10).mean()),over90=int((e>90).sum()))
def kp_stats(e):
    a=np.asarray(e,dtype=float)
    if not len(a):return dict(n=0,median=None,mean=None,within_0p10=None)
    return dict(n=len(a),median=float(np.median(a)),mean=float(a.mean()),within_0p10=float((a<=.10).mean()))
def error(r,k):return None if r['reference_angle'] is None or r[k] is None else abs(r[k]-r['reference_angle'])
def paired(rows,a,b):
    q=[(r,error(r,a),error(r,b)) for r in rows if error(r,a) is not None and error(r,b) is not None]
    by={}
    for r,x,y in q:by.setdefault(r['photo_id'],[]).append(y-x)
    d=np.asarray([np.mean(v) for v in by.values()])
    ci=None
    if len(d)>=2:
        rng=np.random.default_rng(20261229);ci=np.quantile(rng.choice(d,(10000,len(d)),replace=True).mean(1),[.025,.975]).tolist()
    return dict(a=a,b=b,n_cases=len(q),n_photos=len(by),a_error=stats([x for _,x,y in q]),b_error=stats([y for _,x,y in q]),delta_mean_photo_weighted=float(d.mean()) if len(d) else None,ci95=ci)
def summarize(rows):
    out={}
    for stage,q in [('original',[r for r in rows if r['phi']==0]),('rotated',[r for r in rows if r['phi']!=0])]:
        ref=[r for r in q if r['reference_angle'] is not None]
        out[stage]={'n_cases':len(q),'n_reference':len(ref),'n_photos':len({r['photo_id'] for r in ref}),
            'errors':{k:stats([error(r,k) for r in ref if error(r,k) is not None]) for k in METHODS},
            'paired':[paired(ref,*p) for p in [('legacy','pose'),('legacy_gate','pose'),('legacy','view_gate'),('legacy_gate','view_gate'),('pose','pose_corrected'),('view_gate','view_gate_corrected'),('legacy_corrected','pose_corrected'),('legacy_corrected','view_gate_corrected')]]}
    o=[r for r in rows if r['phi']==0]
    view_names=['side','oblique','frontal_or_uncertain']
    norm=lambda v: 'frontal_or_uncertain' if v in ('frontal','uncertain') else v
    out['view_confusion']={v:{p:sum(norm(r['visual_view'])==v and r['view_pred']==p for r in o) for p in view_names} for v in view_names}
    out['keypoint_normalized_error']={k:kp_stats([r['keypoint_error_normalized'][i] for r in o if r['keypoint_error_normalized'][i] is not None]) for i,k in enumerate(['base','crown','junction'])}
    out['axis_gate_nonreference_count']=sum(r['reference_angle'] is None and r['view_gate'] is not None for r in o)
    out['axis_gate_nonreference_total']=sum(r['reference_angle'] is None for r in o)
    out['direction_strata']={}
    for name,lo,hi in [('up',0,60),('side',60,120),('down',120,181)]:
        r=[r for r in o if r['reference_angle'] is not None and lo<=r['reference_angle']<hi]
        out['direction_strata'][name]={'n':len(r),**{m:stats([error(x,m) for x in r if error(x,m)is not None]) for m in ['legacy','pose','view_gate']}}
    return out
if __name__=='__main__':
    out={n:summarize(json.loads((D/f'{n}_results.json').read_text())) for n in ['holdout','challenge']}
    (D/'summary.json').write_text(json.dumps(out,indent=2,allow_nan=False))
    print(json.dumps(out,indent=2,allow_nan=False))
