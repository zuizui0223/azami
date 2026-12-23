"""Aggregate-only replay of archived observation and photo level medians.
Run on authorized locally reassembled exhaustive source, never export record IDs.
Equal taxon, then equal observation, then equal photo; exact nested total variance.
"""
from pathlib import Path
import argparse,hashlib,json,zipfile,itertools
import numpy as np
import pandas as pd
TRAITS={'angle':'orientation_angle_degrees_median','chroma':'corolla_lab_chroma_median','outline':'shape_aspect_ratio_median'}
BASE='exhaustive_merged/'
SHA='5f18b42d18cfcb81691c38ce0f04bcef754e6a67382025ea90110dbc50ae194b'

def decompose(p,trait,repeat):
    # Equal weight across taxa, then observations, then available photos.
    g=p[['taxon_name','obs_id',trait]].dropna()
    g=g.assign(square=g[trait]**2)
    a=g.groupby(['taxon_name','obs_id'],sort=True).agg(mean=(trait,'mean'),sq=('square','mean'),n=(trait,'size')).reset_index()
    assert (a.n>=1).all()
    if repeat:a=a[a.n>=2].copy()
    a['within_photo']=(a.sq-a['mean']**2).clip(lower=0)
    a['mean_sq']=a['mean']**2
    t=a.groupby('taxon_name').agg(obs_mean=('mean','mean'),obs_mean_sq=('mean_sq','mean'),photo=('within_photo','mean'),sq=('sq','mean'),n=('n','size'))
    grand=t.obs_mean.mean()
    vt=np.mean((t.obs_mean-grand)**2)
    vo=np.mean(t.obs_mean_sq-t.obs_mean**2)
    vp=t.photo.mean()
    total=t.sq.mean()-grand**2
    np.testing.assert_allclose(vt+vo+vp,total,rtol=1e-10,atol=1e-10)
    return dict(trait=trait,subset='repeat_only' if repeat else 'all_usable',taxa=len(t),observations=len(a),photos=int(a.n.sum()),between_taxa=vt/total,between_obs_within_taxon=vo/total,within_obs_between_photos=vp/total,total_variance=total,within_taxon_observation_fraction=vo/(vo+vp),within_photo_rms=np.sqrt(vp))

def check_ref(o,ref,col,name,group,expected):
    # Exact source names, no ad hoc synonym matching. Fixed >=5 source observations.
    b=o.groupby('taxon_name')[col].agg(n='count',median='median').reset_index()
    result=ref.merge(b,on='taxon_name',how='left',validate='one_to_one')
    result['n']=result.n.fillna(0).astype(int);result['eligible']=result.n>=5
    result.to_csv(out/f'{name}_taxa.csv',index=False)
    q=result[result.eligible];v=q['median'].to_numpy();state=q[group].to_numpy()==expected
    if min(state.sum(),(~state).sum())==0:return
    stat=lambda a: float(np.median(v[a])-np.median(v[~a]))
    diff=stat(state);vals=[]
    for idx in itertools.combinations(range(len(v)),int(state.sum())):
        a=np.zeros(len(v),bool);a[list(idx)]=True;vals.append(stat(a))
    summary=dict(test=name,n_expected=int(state.sum()),n_other=int((~state).sum()),expected_median=float(np.median(v[state])),other_median=float(np.median(v[~state])),difference=diff,exact_directional_p=float(np.mean(np.array(vals)>=diff-1e-12)),pairwise_order=float(np.mean(v[state,None]>v[~state][None,:])+.5*np.mean(v[state,None]==v[~state][None,:])))
    return summary

if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('archive',type=Path);ap.add_argument('--out',type=Path,required=True);ap.add_argument('--refs',type=Path,required=True);a=ap.parse_args();out=a.out;out.mkdir(parents=True,exist_ok=True)
    with a.archive.open('rb') as f:assert hashlib.file_digest(f,'sha256').hexdigest()==SHA
    with zipfile.ZipFile(a.archive) as z:
        def read(level,cols):
            with z.open(BASE+'exhaustive_continuous_'+level+'_level.csv') as f:
                return pd.read_csv(f,usecols=cols,encoding='utf-8-sig',dtype={'obs_id':'int64'})
        p=read('photo',['obs_id','photo_id','taxon_name',*TRAITS.values()])
        o=read('observation',['obs_id','taxon_name','n_photos_observation',*TRAITS.values()])
    assert len(o)==406582 and len(p)==637745 and o.obs_id.is_unique and p.photo_id.is_unique
    assert o.n_photos_observation.gt(1).sum()==137492
    # Use source-assigned taxon labels; require within-observation consistency.
    assert p.groupby('obs_id').taxon_name.nunique().max()==1
    assert p[['obs_id','taxon_name']].drop_duplicates().merge(o[['obs_id','taxon_name']],on='obs_id',validate='one_to_one').eval('taxon_name_x==taxon_name_y').all()
    rows=[]
    for trait,col in TRAITS.items():
        for repeat in [True,False]:
            row=decompose(p,col,repeat);row['trait']=trait;rows.append(row)
    pd.DataFrame(rows).to_csv(out/'nested_variance.csv',index=False)
    assert [r['observations'] for r in rows if r['subset']=='repeat_only']==[96889,113104,102552]
    orient=pd.read_csv(a.refs/'literature_orientation_external_validation_taxa.csv');orient=orient[orient.strict_analysis_eligible][['taxon_name','literature_state','source_title','source_url']].copy()
    colour=pd.read_csv(a.refs/'colour_reference.csv')
    results=[check_ref(o,orient,TRAITS['angle'],'orientation_reference','literature_state','nodding'),check_ref(o,colour,TRAITS['chroma'],'colour_reference','state','pigmented')]
    (out/'reference_summary.json').write_text(json.dumps(results,indent=2)+'\n')
    print(pd.DataFrame(rows).to_string(index=False));print(json.dumps(results,indent=2))
