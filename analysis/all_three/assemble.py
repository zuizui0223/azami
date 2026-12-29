"""Join full independent measurement archives; no historical eligibility gate for the new traits."""
import argparse,hashlib,json,sys
from pathlib import Path
import numpy as np,pandas as pd
D=Path(__file__).resolve().parent
sys.path.insert(0,str(D.parent/'orientation_production'))
from production import unseal,seal
NEW=['new_angle','new_chroma','new_outline']
N=406582
def valid(q):
    return q.new_angle.between(0,180)&np.isfinite(q.new_chroma)&q.new_chroma.ge(0)&np.isfinite(q.new_outline)&q.new_outline.gt(0)
def combine(c,final):
    assert len(c)==len(final)==N
    assert c.obs_id.is_unique and final.obs_id.is_unique and c.obs_id.notna().all() and final.obs_id.notna().all()
    assert set(c.obs_id)==set(final.obs_id)
    q=c[['obs_id','validity_only']].merge(final[['obs_id','chroma_final_median','outline_final_median']],on='obs_id',validate='one_to_one')
    q.columns=['obs_id',*NEW]
    for k in NEW: assert np.isfinite(q[k].dropna()).all()
    assert q.new_angle.dropna().between(0,180).all() and q.new_chroma.dropna().ge(0).all() and q.new_outline.dropna().gt(0).all()
    return q
def build_native(raw,prior,q,climate,traits):
    assert raw.obs_id.is_unique and prior.obs_id.is_unique and q.obs_id.is_unique
    assert set(prior.obs_id)<=set(raw.obs_id)
    cols=['obs_id','accepted_key','taxon_name','latitude','longitude',*climate,*traits]
    raw=raw.merge(q,on='obs_id',how='left',validate='one_to_one',sort=False)
    base=np.isfinite(raw[['latitude','longitude',*climate]].to_numpy(float)).all(1)
    take=base&valid(raw)
    primary=raw.loc[take,cols].copy()
    primary[traits]=raw.loc[take,NEW].to_numpy()
    pair_old=prior[prior.obs_id.isin(primary.obs_id)][cols].copy()
    pair_new=pair_old.copy()
    pair_new[traits]=primary.set_index('obs_id').loc[pair_old.obs_id,traits].to_numpy()
    assert pair_old.obs_id.equals(pair_new.obs_id)
    pd.testing.assert_frame_equal(pair_old.drop(columns=traits),pair_new.drop(columns=traits))
    return dict(prior_v51=prior[cols],paired_old=pair_old,paired_new=pair_new,full_new=primary),dict(source=len(raw),new_only=int((~primary.obs_id.isin(prior.obs_id)).sum()),old_only=int((~prior.obs_id.isin(primary.obs_id)).sum()),new_trait_available={k:int(raw[k].notna().sum()) for k in NEW},unmatched=int((~raw.obs_id.isin(q.obs_id)).sum()))
def main():
    p=argparse.ArgumentParser()
    sub=p.add_subparsers(dest='mode',required=True)
    u=sub.add_parser('combine')
    for k in ['angle','final','out']:u.add_argument('--'+k,type=Path,required=True)
    v=sub.add_parser('native')
    for k in ['source','receipt','prior','combined','out']:v.add_argument('--'+k,type=Path,required=True)
    a=p.parse_args();a.out.mkdir(parents=True,exist_ok=True)
    if a.mode=='combine':
        r=json.loads((a.final/'aggregate_receipt.json').read_text())
        assert (r['heads'],r['photos'],r['observations'])==(1255791,637745,N) and r['requested_heads_accounted'] is True
        assert 'GrabCut' in r['canonical_outline'] and 'GrabCut' in r['chroma']
        c=unseal(a.angle/'orientation-all-observations.aesgcm','orientation-all-observations-v1',{'obs_id':str})
        f=unseal(a.final/'observations-final.aesgcm','azami-final-traits-observation-v1',{'obs_id':str})
        q=combine(c,f)
        assert q.new_angle.notna().sum()==319303
        seal(q,a.out/'three-new.aesgcm','azami-all-three-new-v1')
        z=dict(archive=dict(heads=1255791,photos=637745,observations=N),available={k:int(q[k].notna().sum()) for k in NEW},joint_complete=int(valid(q).sum()),protocols=dict(new_angle='C validity-gated organ-axis rotation TTA',new_chroma=r['chroma'],new_outline=r['canonical_outline']),historical_trait_fallback=False)
    else:
        from analysis.v4.s1_climate_trait_hypervolume import PHENOTYPE,CLIMATE,SOURCE_N
        climate=list(CLIMATE+('chelsa_bio04','chelsa_bio15'));traits=list(PHENOTYPE)
        assert traits==['orientation_image_vertical_angle','corolla_lab_chroma','capitulum_outline_aspect_ratio']
        r=json.loads(a.receipt.read_text())
        assert r['prepared_table_sha256']==hashlib.sha256(a.source.read_bytes()).hexdigest()
        raw=pd.read_csv(a.source,usecols=['obs_id','accepted_key','taxon_name','latitude','longitude',*climate,*traits],dtype={'obs_id':str},low_memory=False)
        assert len(raw)==SOURCE_N==313350
        prior=unseal(a.prior/'prior_v51.aesgcm','orientation-all-native-prior_v51-v1',{'obs_id':str})
        assert len(prior)==157493 and prior.accepted_key.nunique()==241
        q=unseal(a.combined/'three-new.aesgcm','azami-all-three-new-v1',{'obs_id':str})
        arms,z=build_native(raw,prior,q,climate,traits)
        taxonomy=unseal(a.prior/'taxonomy.aesgcm','orientation-all-native-taxonomy-v1')
        seal(taxonomy,a.out/'taxonomy.aesgcm','orientation-all-native-taxonomy-v1')
        for k,g in arms.items():
            seal(g,a.out/f'{k}.aesgcm',f'orientation-all-native-{k}-v1')
            z[k]={'observations':len(g),'taxa':g.accepted_key.nunique()}
    (a.out/'receipt.json').write_text(json.dumps(z,indent=2))
    print('ALL_THREE_RECEIPT',json.dumps(z),flush=True)
if __name__=='__main__':main()
