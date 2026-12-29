"""Compare frozen per-head predictions with frozen blinded AI visual labels.
No original record/coordinate/source photo/taxon identifiers are exported.
Reference endpoints are estimated from actual images, not measured true 3D
angles or independently human-validated labels.
"""
import argparse,hashlib,json,sys
from pathlib import Path
import numpy as np
import pandas as pd
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'orientation_production'))
try:
    from production import unseal,KEY,METHODS
except ImportError:
    sys.path.insert(0,str(Path.cwd()/'analysis/orientation_production'))
    from production import unseal,KEY,METHODS
REFSHA='45f1b48f561b3a6fb2acd6bfe61f0e845199779f85fd099e1de676309f931a7e'
def wilson(k,n):
    if n==0:return None
    p=k/n;z=1.95996398454;d=1+z*z/n;c=(p+z*z/(2*n))/d;h=z*np.sqrt(p*(1-p)/n+z*z/(4*n*n))/d
    return [float(c-h),float(c+h)]
def stats(d,m):
    ref=d.ref_angle.notna()
    accept=d[m].notna()
    ok=ref&accept;notref=~ref
    e=d.loc[ok,m]-d.loc[ok,'ref_angle'];ae=e.abs()
    def num(v):return float(v) if pd.notna(v) else None
    k=int(ok.sum());n=int(ref.sum());bad=int((notref&accept).sum());nn=int(notref.sum())
    return dict(n=len(d),ref_n=n,ref_accepted=k,reference_retention=k/n if n else None,
              retention_ci95=wilson(k,n),nonref_n=nn,nonref_accepted=bad,
              nonref_acceptance=bad/nn if nn else None,nonref_ci95=wilson(bad,nn),
              strict_reference_fraction_of_accepted=k/(k+bad) if k+bad else None,
              median_absolute_error=num(ae.median()),mean_absolute_error=num(ae.mean()),
              p90_absolute_error=num(ae.quantile(.9)),median_signed_error=num(e.median()),
              error_gt90=int((ae>90).sum()),error_le15=int((ae<=15).sum()),
              mean_abs_error_taxon_equal=num(ae.groupby(d.loc[ok,'accepted_key']).mean().mean()))
def paired(d,a,b):
    q=d[d.ref_angle.notna()&d[a].notna()&d[b].notna()].copy()
    if q.empty:return dict(n_common=0)
    ea=(q[a]-q.ref_angle).abs();eb=(q[b]-q.ref_angle).abs()
    delta=eb-ea;cl=delta.groupby(q.accepted_key).mean().to_numpy()
    rng=np.random.default_rng(20261229)
    boot=rng.choice(cl,size=(10000,len(cl)),replace=True).mean(axis=1)
    return dict(n_common=len(q),n_taxa=len(cl),median_abs_a=float(ea.median()),median_abs_b=float(eb.median()),
        mean_abs_a=float(ea.mean()),mean_abs_b=float(eb.mean()),mean_change_photo_equal=float(delta.mean()),
        mean_change_taxon_equal=float(cl.mean()),cluster_bootstrap_ci95=np.quantile(boot,[.025,.975]).tolist(),
        n_improved=int((delta<0).sum()),n_worse=int((delta>0).sum()))
def main():
    p=argparse.ArgumentParser()
    for k in ['labels','input','output','aggregate']:p.add_argument('--'+k,type=Path,required=True)
    a=p.parse_args()
    assert hashlib.sha256(a.labels.read_bytes()).hexdigest()==REFSHA
    lab=pd.read_csv(a.labels,dtype={'review_id':str})
    assert len(lab)==447 and lab.review_id.tolist()==[f'B{i:05d}' for i in range(1,448)]
    ref=lab.view.isin(['side','oblique']);coords=['base_x','base_y','crown_x','crown_y']
    assert lab[coords].notna().all(axis=1).equals(ref) and ref.sum()==105
    assert lab.loc[ref,coords].apply(lambda x:x.between(0,100)).all().all()
    dx=lab.crown_x-lab.base_x;dy=lab.crown_y-lab.base_y
    assert np.hypot(dx[ref],dy[ref]).gt(0).all()
    lab['ref_angle']=np.degrees(np.arccos(np.clip(-dy/np.hypot(dx,dy),-1,1)))
    r=unseal(a.input/'blind-review-roster.aesgcm','orientation-blind-review-v1',{k:str for k in KEY})
    assert len(r)==447 and r.review_id.is_unique
    h=unseal(a.aggregate/'head-comparisons.aesgcm','orientation-head-comparisons-v1',{k:str for k in KEY})
    assert len(h)==11790 and not h.duplicated(['queue_id','det_index']).any()
    o=unseal(a.aggregate/'observation-comparisons.aesgcm','orientation-observation-comparisons-v1',{'obs_id':str})
    assert len(o)==3020 and o.obs_id.is_unique
    d=lab.merge(r[['review_id']+KEY],on='review_id',validate='one_to_one').merge(h,on=KEY,validate='one_to_one').merge(o[['obs_id','accepted_key']],on='obs_id',validate='one_to_one')
    assert len(d)==447 and d.accepted_key.nunique()==241
    for m in METHODS: assert d[m].dropna().between(0,180).all()
    d['resolution']=pd.cut(d[['width','height']].min(axis=1),bins=[0,47,95,np.inf],labels=['lt48','48_95','ge96'])
    d['ref_direction']=pd.cut(d.ref_angle,bins=[-1,60,120,181],right=False,labels=['up','lateral','down'])
    summary=dict(label_source='single blinded AI visual assessor, approximate 2D landmarks; human expert validation pending',n=447,reference_n=105,nonreference_n=342,
                 reference_taxa=int(d.loc[ref,'accepted_key'].nunique()),label_sha256=REFSHA,
                 view_counts={str(k):int(v) for k,v in d.view.value_counts().items()},
                 method_stats={m:stats(d,m) for m in METHODS},
                 paired={m:paired(d,'legacy_replay',m) for m in METHODS if m!='legacy_replay'},
                 paired_tta_vs_pose=paired(d,'pose','tta_pose'),by_view={},by_ref_direction={},by_resolution={})
    for field in ['view','ref_direction','resolution']:
        summary['by_'+field]={str(k):{m:stats(g,m) for m in METHODS} for k,g in d.groupby(field,observed=True)}
    # Definitive non-head categories vs other nonreference: a bud or truncated
    # head may still have a valid biological axis; do not conflate the groups.
    summary['definite_no_flower_head']={m:stats(d[d.view.isin(['vegetative','not_head'])],m) for m in METHODS}
    # Fixed common denominator for all methods; not optimized for either arm.
    common=d[d.ref_angle.notna()&d[METHODS].notna().all(axis=1)]
    summary['all_method_common']={m:stats(common,m) for m in METHODS}
    a.output.mkdir(parents=True,exist_ok=True)
    (a.output/'blind_summary.json').write_text(json.dumps(summary,indent=2,allow_nan=False))
    print(json.dumps({k:v for k,v in summary.items() if k not in ['by_view','by_resolution','by_ref_direction','all_method_common']},allow_nan=False),flush=True)
    print('DIRECTION',json.dumps({k:{m:{'ref_n':v['ref_n'],'ref_accepted':v['ref_accepted'],'median_absolute_error':v['median_absolute_error'],'median_signed_error':v['median_signed_error']} for m,v in x.items()} for k,x in summary['by_ref_direction'].items()},allow_nan=False),flush=True)
if __name__=='__main__':main()
