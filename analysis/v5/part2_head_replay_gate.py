"""Source-free validator for head-level replay of frozen observation medians.
Call only with an independently identified, authenticated complete head table.
Returns counts and booleans only; never exports head/observation/photo IDs.
"""
import numpy as np
import pandas as pd

TRAITS = {'orientation_angle_degrees': 'orientation_status',
          'corolla_lab_chroma': 'colour_status',
          'shape_aspect_ratio': 'shape_status'}
HEAD_KEY = 'annotation_unit_id'
KEYS = ['obs_id', 'photo_id', HEAD_KEY]


def check_replay(heads, observations, photos):
    """Replay legacy 73_merge_exhaustive_continuous_shards aggregation.

    `observations` must be the frozen target roster with raw medians/counts.
    `photos` must be the authenticated original photo roster with a Boolean
    archive-eligibility flag. No current permission is inferred.
    Nonmatching data fail closed instead of being silently filtered.
    """
    required = set(KEYS) | set(TRAITS) | set(TRAITS.values())
    assert required <= set(heads.columns), 'head schema incomplete'
    assert heads[KEYS].notna().all().all(), 'missing head keys'
    assert not heads[KEYS].astype(str).apply(lambda c: c.str.strip().eq('')).any().any(), 'blank head keys'
    assert heads[HEAD_KEY].is_unique, 'duplicate annotation unit'
    assert observations.obs_id.notna().all() and observations.obs_id.is_unique
    assert photos[['obs_id', 'photo_id']].notna().all().all() and photos.photo_id.is_unique
    assert photos.eligible.notna().all() and pd.api.types.is_bool_dtype(photos.eligible)
    target = pd.Index(observations.obs_id)
    assert len(target) > 0
    h = heads.loc[heads.obs_id.isin(target)].copy()
    assert set(h.obs_id) == set(target), 'target observation missing from head source'
    h = h.merge(photos[['obs_id', 'photo_id', 'eligible']], on=['obs_id', 'photo_id'], how='left', validate='many_to_one')
    assert h.eligible.notna().all(), 'head photo not in authenticated observation roster'
    raw = observations.set_index('obs_id').loc[target]
    okcols=[]
    for trait, status in TRAITS.items():
        val = pd.to_numeric(h[trait], errors='coerce')
        # Preserve the original usable-status plus nonmissing numeric rule.
        ok = h[status].astype(str).eq('usable') & val.notna()
        name = '_contributes_' + trait
        h[name] = ok
        okcols.append(name)
        group = val.loc[ok].groupby(h.loc[ok, 'obs_id'])
        med = group.median().reindex(target).to_numpy(float)
        n = group.size().reindex(target, fill_value=0).to_numpy(int)
        expect_n = raw[trait+'_n_usable_heads'].to_numpy(float)
        assert np.isfinite(expect_n).all() and (expect_n>=1).all() and (expect_n==np.floor(expect_n)).all()
        np.testing.assert_array_equal(n, expect_n)
        np.testing.assert_allclose(med, raw[trait+'_median'].to_numpy(float), rtol=0, atol=1e-10)
    common = h[okcols].all(axis=1)
    contributing = h[okcols].any(axis=1)
    count = h.groupby('obs_id')[okcols].sum().reindex(target, fill_value=0)
    one_each = count.eq(1).all(axis=1)
    common_by_obs = common.groupby(h.obs_id).sum().reindex(target, fill_value=0)
    eligible_common = (common & h.eligible).groupby(h.obs_id).sum().reindex(target, fill_value=0)
    one_common = one_each & common_by_obs.eq(1)
    # If each endpoint has exactly one donor, an actual intersection is the
    # only way to verify that all three values come from that same head.
    assert (common_by_obs <= count.min(axis=1)).all()
    assert (eligible_common <= common_by_obs).all()
    return dict(observations=len(target), heads=len(h), contributing_heads=int(contributing.sum()),
                all_three_usable_heads=int(common.sum()), all_three_usable_archive_eligible_heads=int((common & h.eligible).sum()),
                observations_with_common_head=int(common_by_obs.gt(0).sum()),
                observations_with_archive_eligible_common_head=int(eligible_common.gt(0).sum()),
                one_head_each_trait=int(one_each.sum()),
                one_head_each_trait_same_head=int(one_common.sum()),
                one_head_each_trait_different_heads=int((one_each & ~one_common).sum()),
                one_head_each_trait_same_head_archive_eligible=int((one_common & eligible_common.eq(1)).sum()),
                median_and_count_replay=True, current_permission_verified=False,
                stage_validated=False, sex_validated=False)


def self_test():
    # A: common head; B: three distinct contributing heads; C: two common
    # heads, only one archive-eligible. Unusable measurements are ignored.
    rows=[]
    for obs, p, head, vals, use in [
        ('A','1','a',[10.,20.,1.], [True]*3),
        ('B','2','b1',[30.,99.,99.],[True,False,False]),
        ('B','2','b2',[99.,40.,99.],[False,True,False]),
        ('B','2','b3',[99.,99.,1.2],[False,False,True]),
        ('C','3','c1',[40.,50.,1.2],[True]*3),
        ('C','4','c2',[60.,70.,1.4],[True]*3)]:
        row=dict(zip(KEYS,[obs,p,head])); row.update(dict(zip(TRAITS,vals)))
        row.update(dict(zip(TRAITS.values(),['usable' if v else 'unusable' for v in use])))
        rows.append(row)
    heads=pd.DataFrame(rows)
    obs=pd.DataFrame({'obs_id':['A','B','C']})
    for trait,values in zip(TRAITS,[[10,30,50],[20,40,60],[1,1.2,1.3]]):
        obs[trait+'_median']=values;obs[trait+'_n_usable_heads']=[1,1,2]
    photos=pd.DataFrame(dict(obs_id=['A','B','C','C'],photo_id=['1','2','3','4'],eligible=[True,True,True,False]))
    result=check_replay(heads,obs,photos)
    expected=dict(observations=3, heads=6, contributing_heads=6,all_three_usable_heads=3,
                  all_three_usable_archive_eligible_heads=2,observations_with_common_head=2,
                  observations_with_archive_eligible_common_head=2,one_head_each_trait=2,
                  one_head_each_trait_same_head=1,one_head_each_trait_different_heads=1,
                  one_head_each_trait_same_head_archive_eligible=1)
    assert all(result[k]==v for k,v in expected.items())
    failures=[]
    wrong=obs.copy();wrong.loc[0,'corolla_lab_chroma_median']=21
    for name,h,o,p in [('wrong_median',heads,wrong,photos),('wrong_photo',heads.assign(photo_id=['x','2','2','2','3','4']),obs,photos),('duplicate_head',pd.concat([heads,heads.iloc[:1]]),obs,photos),('missing_head',heads.iloc[:-1],obs,photos)]:
        try: check_replay(h,o,p)
        except AssertionError: failures.append(name)
        else: raise AssertionError('did not reject '+name)
    assert len(failures)==4
    return {'synthetic_result':result,'expected_failures_rejected':failures}

if __name__=='__main__':
    import json
    print(json.dumps(self_test(),indent=2))
