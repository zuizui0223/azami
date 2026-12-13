"""Private, local-only integration with the exact frozen S2 loader from PR315.
Run from that repository checkout, with the recovered original archives.
No raw data are written outside the temporary private work directory.
"""
import argparse, gc, gzip, hashlib, json, shutil, tempfile
from pathlib import Path
from zipfile import ZipFile
import numpy as np
import pandas as pd
try:
    from analysis.v5 import common_head_core as C
except ImportError:
    import common_head_core as C

HEAD_SHA='5f18b42d18cfcb81691c38ce0f04bcef754e6a67382025ea90110dbc50ae194b'
MEAS_SHA='b49a093c849928c456d6747ec51772b5a6b78debb2ae5eb5dbe2a91b08f66dd7'
META_SHA='2f216652602a0b3c42b64780d9b31a3ecb2e7fc1300b28b303e8c369b31884ae'
AUTH_SHA='ec0e3b67c2fb81d4d1dd8a9215585e4523abcbf8085959854ec80dc826a56ca1'
PRIOR_SHA='c890a350c71b5a1d2416fe79c0e874ffe3dd2c62ea3feaf98bbe8ccf748ae2bf'
COMP={'arvense':'d0f1ce813ace765a04158654c62f407703f0f7399878b838accb87d5e88eb038','vulgare':'aea6114ca69da19ad1006869e257ccb50f8439c3a0f32d2a7672b57afd3897f5'}


def digest(path):
    h=hashlib.sha256()
    with path.open('rb') as f:
        for b in iter(lambda:f.read(2**20),b''):h.update(b)
    return h.hexdigest()


def member(z, name):
    names=[m.filename for m in z.infolist() if not m.is_dir() and Path(m.filename).name==name]
    assert len(names)==1, ('missing or ambiguous original member',name)
    return names[0]


def prepare(a, private):
    # Exact original restoration without adding new encryption keys or permissions.
    from analysis.v4 import native_introduced_opportunity as A
    from analysis.v5 import part2_native_repertoire_breadth as B
    from analysis.v5 import part2_head_aggregation_module_sensitivity as M
    assert a.head_archive.stat().st_size==923684917
    for p,s in ((a.head_archive,HEAD_SHA),(a.metadata_archive,META_SHA),(a.authority,AUTH_SHA),(a.pr315,PRIOR_SHA),
                (a.ca_components,COMP['arvense']),(a.cv_components,COMP['vulgare'])):
        assert p.is_file() and digest(p)==s, 'missing or changed pinned input'
    with ZipFile(a.head_archive) as z:
        clear=z.read(member(z,'exhaustive_continuous_observation_level.csv'))
    assert len(clear)==122107588 and hashlib.sha256(clear).hexdigest()==MEAS_SHA
    with gzip.open(private/'original-measured.csv.gz','wb') as f:f.write(clear)
    shutil.copyfile(a.authority,private/'authority350.zip')
    shutil.copyfile(a.ca_components,private/'component_arvense.zip')
    shutil.copyfile(a.cv_components,private/'component_vulgare.zip')
    auth=A.authority_source(a.authority.read_bytes())
    photos=A.source_photos(a.metadata_archive.read_bytes())
    f=A.source_roster(photos,auth);del photos,auth;gc.collect()
    f=A.append_observation_measures(f,clear);del clear;gc.collect()
    f=f.loc[f.taxon_name.isin(A.TARGET)&f.eligibility_reason.isin(['include','range_introduced'])].copy()
    f['range_state']=np.where(f.native_primary,'native','introduced')
    assert len(f)==297622 and f.obs_id.is_unique and f.user_id.notna().all()
    cols=['obs_id','taxon_name','accepted_key','user_id','latitude','longitude','observed_on','quality_grade','tdwg1','tdwg_level3_code','range_state','orientation_eligible']
    f[cols].to_csv(private/'focal_wild.csv.gz',index=False,compression='gzip');del f;gc.collect()
    # Both loaders point to the isolated temporary private directory.
    B.ROOT=private.parent;M.PRIV=private
    return B,M


def subset_table(z,name,fields,target):
    pieces=[];total=0
    with z.open(member(z,name)) as f:
        for t in pd.read_csv(f,usecols=fields,dtype={k:str for k in ('obs_id','photo_id','annotation_unit_id') if k in fields},chunksize=100000):
            total+=len(t);p=t.loc[t.obs_id.isin(target)]
            if len(p):pieces.append(p)
    assert pieces
    return pd.concat(pieces,ignore_index=True),total


def run(a):
    # Never use this as a public Actions artifact uploader; raw inputs stay local.
    root=a.private_work.resolve();root.mkdir(mode=0o700,parents=True,exist_ok=True)
    assert 'private' in root.parts and 'public' not in root.parts
    assert not a.out.exists(), 'refusing to overwrite prior aggregate results'
    out={k:[] for k in ('coverage','support','scores','states','pooled_replay')}
    with tempfile.TemporaryDirectory(prefix='common-head-',dir=root) as d:
        private=Path(d)/'private';private.mkdir(mode=0o700)
        B,M=prepare(a,private)
        with ZipFile(a.pr315) as z:
            assert z.testzip() is None
            old=pd.read_csv(z.open('scores.csv'),keep_default_na=False).query('group=="full" and context=="pooled"').set_index(['species','geography','weight'])
            assert len(old)==8 and old.index.is_unique
        raw=pd.read_csv(private/'original-measured.csv.gz',usecols=['obs_id']+[t+s for t in C.TRAITS for s in ('_median','_n_usable_heads')],dtype={'obs_id':str}).set_index('obs_id')
        assert len(raw)==406582 and raw.index.is_unique
        total=0
        for sp,expected in [('arvense',(45875,40577)),('vulgare',(30560,44077))]:
            sn,si=B.load('Cirsium '+sp)
            assert (len(sn),len(si))==expected
            f=pd.concat([sn,si],ignore_index=True);total+=len(f)
            target=set(f.obs_id);assert len(target)==len(f)
            with ZipFile(a.head_archive) as z:
                heads,hn=subset_table(z,'exhaustive_continuous_head_level.csv',['obs_id','photo_id','annotation_unit_id',*C.TRAITS,*C.STATUS],target)
            assert hn==1255791
            with ZipFile(a.metadata_archive) as z:
                p,pn=subset_table(z,'photo_metadata_merged.csv',['obs_id','photo_id','photo_license_code','photo_attribution'],target)
            assert pn==1122854
            photos=M.E.license_flags(p);del p
            obs=f[['obs_id','range_state']].merge(raw.reset_index(),on='obs_id',how='left',validate='one_to_one')
            assert obs.obs_id.equals(f.obs_id)
            r=C.replay(obs,heads,photos);del heads,photos,obs;gc.collect()
            # Exact threshold/order replay for the observation-level PR315 states.
            np.testing.assert_allclose(r['orig'],f[list(M.F.COLS)].to_numpy(float)[:,[1,0,2]],atol=C.TOL,rtol=0)
            native=f.range_state.eq('native').to_numpy();u=f.user_id.to_numpy(str)
            comp=M.component(f,sp);contexts=M.contexts(f,native)
            for arm,mask in [('native',native),('introduced',~native)]:
                out['coverage'].append(dict(species='Cirsium '+sp,range_state=arm,records=int(mask.sum()),
                    any_raw_common=int((mask&(r['raw_n']>0)).sum()),any_valid_common=int((mask&(r['n']>0)).sum()),
                    raw_common_heads=int(r['raw_n'][mask].sum()),valid_common_heads=int(r['n'][mask].sum()),
                    archived_eligible_common_observations=int((mask&(r['eligible_n']>0)).sum()),
                    one_each_same_head=int((mask&r['one_each']&(r['raw_n']==1)).sum()),
                    one_each_distinct_heads=int((mask&r['one_each']&(r['raw_n']==0)).sum())))
            for weight in ('record','observer'):
                w=np.zeros(len(f))
                for m in (native,~native):w[m]=M.F.weights(u[m],weight)
                for scope,m in [('whole',np.ones(len(f),bool)),('NA',(native&(comp=='N001'))|(~native&(comp=='I001')))]:
                    for name,c in zip(M.CONTEXTS,contexts):
                        meta=dict(species='Cirsium '+sp,geography=scope,weight=weight,context=name)
                        sup,s,st=C.compare(meta,c,u,native,m,w,r)
                        out['support'].append(sup);out['scores'].extend(s);out['states'].extend(st)
                        if name=='pooled':
                            prior=old.loc[(meta['species'],scope,weight)];assert s[0]['status']=='descriptive'
                            keys={t+'_'+cat+'_difference':t+'_'+cat+'_difference' for t in C.NAMES for cat in ('low','middle','high')}
                            keys['joint_marginal_TV']='raw_joint_marginal_TV';keys['joint_conditional_TV']='raw_joint_conditional_TV'
                            err=max(abs(s[0][k]-float(prior[v])) for k,v in keys.items());assert err<C.TOL
                            out['pooled_replay'].append(dict(**meta,numeric_checks=len(keys),max_error=err))
            del r,f,sn,si;gc.collect()
        assert total==161089 and len(out['coverage'])==4 and len(out['support'])==32 and len(out['scores'])==128 and len(out['pooled_replay'])==8
    # Raw temporary data already removed on normal exit or exception.
    a.out.mkdir(parents=True,exist_ok=False)
    for k,v in out.items():
        t=pd.DataFrame(v);assert not set(t)&{'obs_id','photo_id','annotation_unit_id','user_id','latitude','longitude','observed_on'}
        t.to_csv(a.out/(k+'.csv'),index=False)
    receipt=dict(status='COMPLETE_ACTUAL_COMMON_HEAD_COMPARISON',S2=total,rows={k:len(v) for k,v in out.items()},
        original_head_sha256=HEAD_SHA,original_metadata_sha256=META_SHA,prior_PR315_sha256=PRIOR_SHA,
        all_original_medians_counts_replayed=True,aggregate_only=True,stage_validated=False,sex_validated=False,current_permission_verified=False)
    (a.out/'receipt.json').write_text(json.dumps(receipt,indent=2)+'\n');print(json.dumps(receipt,indent=2))


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--self-test',action='store_true')
    for name in ('head-archive','metadata-archive','authority','ca-components','cv-components','pr315','out'):
        p.add_argument('--'+name,type=Path)
    p.add_argument('--private-work',type=Path,default=Path('work/submission/private'))
    a=p.parse_args()
    if a.self_test:print(json.dumps(C.self_test(),indent=2))
    else:
        if not all(getattr(a,n) for n in ('head_archive','metadata_archive','authority','ca_components','cv_components','pr315','out')):p.error('all authenticated source arguments and --out are required')
        run(a)
