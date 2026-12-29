"""Direct hierarchical within/between climate model, not the old projection.
Frozen covariance architecture from prior independent Azami code; no effect-based selection.
"""
import argparse,gc,json,sys
from pathlib import Path
import numpy as np,pandas as pd
from statsmodels.stats.multitest import multipletests
D=Path(__file__).resolve().parent
for p in (D.parent/'orientation_production',D.parent/'orientation_r2_full'):
    sys.path.insert(0,str(p))
from production import unseal
from replay import design,M
from analysis.v5 import part1_grid_free_all_eligible as G
H=M.H
def main():
    p=argparse.ArgumentParser()
    p.add_argument('--input',type=Path,required=True);p.add_argument('--out',type=Path,required=True)
    p.add_argument('--arm',choices=['prior_v51','paired_old','paired_new','full_new'],required=True)
    p.add_argument('--support',choices=['regional1','record'],required=True)
    p.add_argument('--trait',choices=M.TRAITS,required=True);a=p.parse_args()
    a.out.mkdir(parents=True,exist_ok=True)
    d=unseal(a.input/f'{a.arm}.aesgcm',f'orientation-all-native-{a.arm}-v1',{'obs_id':str})
    assert d.obs_id.is_unique
    raw=unseal(a.input/'taxonomy.aesgcm','orientation-all-native-taxonomy-v1')
    mp=pd.read_csv(M.S.MAP);assert len(mp)==174 and mp.species.is_unique
    keys=sorted(d.accepted_key.unique())
    lookup=dict(zip(keys,M.resolve(raw,keys,dict(zip(mp.species,mp.scheme+':'+mp.section)))))
    d['section']=d.accepted_key.map(lookup)
    k=M.TRAITS.index(a.trait)
    if a.support=='regional1':
        s=design(d);lab=s['lab']
        taxa=[dict(z=np.column_stack([t['x'],t['y'][:,k]]),geo=t['geo']) for t in s['taxa']]
        counts=dict(records=s['n_obs'],cells=s['n_cells'],taxa=s['n_taxa'],mapped=s['mapped'],support=s['sup'])
    else:
        _,mean,sd=G.B.prepare(d,'photo_equal')
        taxa,_=G.prepare(d,a.trait,mean,sd)
        lab=np.array([lookup[v] for v in keys])
        counts=dict(records=len(d),cells=None,taxa=len(taxa),mapped=int((lab!='unmapped').sum()))
    seed=20261208+10000*k
    T=H.prepare(taxa,lab,seed,H.M)
    theta,det,dg,var,scale=H.estimate(T,True)
    r,v=H.summaries(det,dg,var,scale,T,a.trait,'vecchia15',H.M)
    # retain all levels, but only within-taxonomy 15-test family is primary;
    # separate among and between-minus-within families in aggregated result.
    f=pd.DataFrame(r);f.insert(0,'support',a.support);f.insert(0,'arm',a.arm)
    f.to_csv(a.out/'hierarchical_coefficients.csv',index=False)
    pd.DataFrame(v).to_csv(a.out/'variance_components.csv',index=False)
    diagnostic=dict(arm=a.arm,support=a.support,trait=a.trait,counts=counts,spatial_range_km=float(scale),**dg)
    (a.out/'diagnostics.json').write_text(json.dumps(diagnostic,indent=2,default=str))
    print('HIERARCHICAL_DIAGNOSTIC',json.dumps(diagnostic,default=str),flush=True)
    print(f.to_csv(index=False),flush=True)
    # Convergence status reported; not silently switched to a competing estimator.
if __name__=='__main__':main()
