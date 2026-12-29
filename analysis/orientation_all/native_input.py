"""Build full and paired native inputs from original climate/taxonomy source.
Only old colour gate retained; new shape eligibility is finite positive adopted
outline, new orientation eligibility is successful frozen validity-only score.
The matched comparison still uses the exact historical v51 complete cohort.
"""
import argparse,hashlib,json,sys
from pathlib import Path
import numpy as np,pandas as pd
D=Path(__file__).resolve().parent
sys.path.insert(0,str(D.parent/'orientation_production'))
from production import unseal,seal,read_axis

def build(d,angles,outline,climate,traits):
    a,c,o=traits
    assert d.obs_id.is_unique and angles.obs_id.is_unique and outline.index.is_unique
    x=d.join(angles.set_index('obs_id'),on='obs_id',validate='one_to_one')
    x['adopted_outline']=x.obs_id.map(outline)
    base=np.isfinite(x[list(climate)+['latitude','longitude',c]].to_numpy(float)).all(1)
    base &= x[c+'__eligible'].fillna(False).eq(True)
    base &= np.isfinite(x.adopted_outline)&x.adopted_outline.gt(0)
    old=base.copy()
    old &= x[a+'__eligible'].fillna(False).eq(True)&x[o+'__eligible'].fillna(False).eq(True)
    old &= x[a].between(0,180)&np.isfinite(x[o])
    new=base & x.validity_only.between(0,180)
    x[o]=x.adopted_outline
    cols=['obs_id','accepted_key','taxon_name','latitude','longitude',*climate,*traits]
    prior=x.loc[old,cols].copy()
    pair_old=x.loc[old&new,cols].copy()
    pair_new=pair_old.copy();pair_new[a]=x.loc[old&new,'validity_only']
    primary=x.loc[new,cols].copy();primary[a]=x.loc[new,'validity_only']
    assert pair_old.obs_id.equals(pair_new.obs_id)
    assert pair_old.drop(columns=a).equals(pair_new.drop(columns=a))
    return {'prior_v51':prior,'paired_old':pair_old,'paired_new':pair_new,'full_new':primary}, {'native_source':len(x),'unmatched_orientation':int((~x.obs_id.isin(angles.obs_id)).sum()),'newly_eligible':int((new&~old).sum()),'lost_old_eligible':int((old&~new).sum())}

def main():
    p=argparse.ArgumentParser()
    for k in ('source','receipt','angle','axis','out'):p.add_argument('--'+k,type=Path,required=True)
    a=p.parse_args()
    from analysis.v4.s1_climate_trait_hypervolume import PHENOTYPE,CLIMATE,SOURCE_N
    climate=CLIMATE+('chelsa_bio04','chelsa_bio15')
    receipt=json.loads(a.receipt.read_text());assert receipt['prepared_table_sha256']==hashlib.sha256(a.source.read_bytes()).hexdigest()
    assert receipt['native_observations']==SOURCE_N==313350 and receipt['environment_decoding_status']=='physical_units_gsp_invalid_encoding_masked_v1'
    d=pd.read_csv(a.source,usecols=['obs_id','accepted_key','taxon_name','latitude','longitude',*climate,*PHENOTYPE,*[k+'__eligible' for k in PHENOTYPE]],dtype={'obs_id':str},low_memory=False)
    assert len(d)==SOURCE_N and d.obs_id.notna().all()
    q=unseal(a.angle/'orientation-all-observations.aesgcm','orientation-all-observations-v1',{'obs_id':str})
    arms,b=build(d,q,read_axis(a.axis),climate,PHENOTYPE)
    assert (len(arms['prior_v51']),arms['prior_v51'].accepted_key.nunique())==(157493,241)
    a.out.mkdir(parents=True,exist_ok=True)
    seal(d[['accepted_key','taxon_name']].drop_duplicates(),a.out/'taxonomy.aesgcm','orientation-all-native-taxonomy-v1')
    for k,z in arms.items():
        seal(z,a.out/f'{k}.aesgcm',f'orientation-all-native-{k}-v1')
        b[k]={'observations':len(z),'taxa':z.accepted_key.nunique()}
    (a.out/'native_receipt.json').write_text(json.dumps(b,indent=2));print(json.dumps(b),flush=True)
if __name__=='__main__':main()
