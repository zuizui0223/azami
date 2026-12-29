"""Re-estimate native results from one unified native input, using pinned v51 engines.
Run with R1 or R2's original upstream checkout (see README).
No significance-dependent inclusion; old/new pair and new full population.
"""
import argparse,json,sys
from pathlib import Path
import numpy as np,pandas as pd
D=Path(__file__).resolve().parent
for path in (D.parent/'orientation_production',D.parent/'axis_reanalysis',D.parent/'orientation_r2_full'):
    sys.path.insert(0,str(path))
from production import unseal

def run_r1(d,arm,out,raw):
    from adopt_r1 import fit,D as DD
    from analysis.v5 import part1_grid_free_all_eligible as V
    source=pd.read_csv(DD.S.MAP)
    assert len(source)==174 and source.species.is_unique
    mapping=dict(zip(source.species,source.scheme+':'+source.section))
    result=fit(d,raw,mapping,'axis_only_matched' if arm=='prior_v51' else arm,out)
    result['comparison']=arm
    _,mu,sd=V.B.prepare(d,'photo_equal')
    values,traits=V.prepare(d,'joint',mu,sd)
    vv,_,_=V.variance_and_signed(values,traits,'joint',V.counts(len(values),202612081))
    tab=pd.DataFrame(vv).query("mode == 'equal_taxon' and level == 'within_taxon'")
    tab.insert(0,'comparison',arm)
    tab.to_csv(out/'variance.csv',index=False)
    pd.DataFrame([result]).to_csv(out/'r1_estimate.csv',index=False)
    print(json.dumps(result,default=str),flush=True)
    g=d.assign(lat_bin=np.floor((d.latitude+90)/5).clip(0,35).astype(int),lon_bin=np.floor((d.longitude+180)/5).clip(0,71).astype(int)).groupby(['lat_bin','lon_bin']).size().rename('records').reset_index()
    assert g.records.sum()==len(d)
    g[g.records>=5].to_csv(out/'native_map.csv',index=False)

def run_r2(d,arm,out,raw):
    from replay import design,fit,rowset,M
    mp=pd.read_csv(M.S.MAP);assert len(mp)==174 and mp.species.is_unique
    keys=sorted(d.accepted_key.unique())
    lab=M.resolve(raw,keys,dict(zip(mp.species,mp.scheme+':'+mp.section)))
    d['section']=d.accepted_key.map(dict(zip(keys,lab)))
    s=design(d)
    # Historic fixed result remains an executable check on the old cohort.
    if arm=='prior_v51':
        assert (s['n_obs'],s['n_cells'],s['n_taxa'])==(153527,7112,63)
        np.testing.assert_allclose([s['beta'][0,0],s['beta'][2,0],s['beta'][4,1]],[.11625,-.18392,.20128],atol=6e-6)
    fits={}
    for k in range(3):fits[k]=fit(s,k);print('COVARIANCE',fits[k][1],flush=True)
    tab=rowset(s,arm,fits);tab.to_csv(out/'r2_estimates.csv',index=False)
    result={k:s[k] for k in ('n_obs','n_taxa','n_cells','mapped','sup','scales')}
    result['covariance']=[v[1] for v in fits.values()]
    (out/'r2_receipt.json').write_text(json.dumps(result,indent=2,default=str))
    print(tab.to_csv(index=False),flush=True)

def main():
    p=argparse.ArgumentParser();p.add_argument('--input',type=Path,required=True);p.add_argument('--out',type=Path,required=True)
    p.add_argument('--arm',choices=['prior_v51','paired_old','paired_new','full_new'],required=True)
    p.add_argument('--result',choices=['r1','r2'],required=True);a=p.parse_args()
    d=unseal(a.input/f'{a.arm}.aesgcm',f'orientation-all-native-{a.arm}-v1',{'obs_id':str})
    assert d.obs_id.is_unique and d.accepted_key.notna().all()
    a.out.mkdir(parents=True,exist_ok=True)
    raw=unseal(a.input/'taxonomy.aesgcm','orientation-all-native-taxonomy-v1')
    (run_r1 if a.result=='r1' else run_r2)(d,a.arm,a.out,raw)
if __name__=='__main__':main()
