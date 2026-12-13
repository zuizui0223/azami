"""Regional alpha on identical coarse climate-bin support and 20 records.

Run only after the unchanged protected S2 restoration. No continuous exact
climate matching, population-diversity estimator, causal effect or p-values.
All candidate I/H/R triplets are retained in support.csv. Invalid sources or
failed replay abort; insufficient scientific support has an explicit status.
"""
import hashlib
import json
import os
import sys
from pathlib import Path
from zipfile import ZipFile

import numpy as np
import pandas as pd

from analysis.v5 import jtnm_regional_alpha as Q
from analysis.v5 import part2_five_climate_availability as C
from analysis.v5 import part2_unconditioned_niche_phenotype as U

A, N, T, F, R = C.A, C.N, C.T, C.F, C.R
OUT = A.ROOT / 'part2_regional_depth_alpha'
BENCHMARK = A.ROOT / 'private/pr282_reference.zip'
BENCHMARK_SHA = '3a4e3fb10a423b989f832b78c3cc6f2557a3b0c426e3e2d0260c95aa42872250'
SOURCE_COUNTS = {'Cirsium arvense': (45875, 40577), 'Cirsium vulgare': (30560, 44077)}
REPRESENTATIONS = ('PC3', 'original5')
CASE = ['species', 'introduced_component', 'native_region', 'representation']
ALPHA_COLUMNS = CASE + ['H_alpha_I', 'H_alpha_H', 'H_alpha_R', 'I_minus_R', 'H_minus_R', 'I_minus_H',
                       'D1_alpha_I', 'D1_alpha_H', 'D1_alpha_R', 'I_vs_H_percent']
OUTPUTS = ('support', 'alpha', 'summary', 'components', 'coverage', 'native_regions', 'replay')
SCHEMAS = {
    'support': CASE + ['severity_I', 'severity_H', 'severity_gap', 'severity_match', 'depth', 'climate_cells']
               + [a + '_' + k for a in Q.ARMS for k in ('records', 'observers', 'eligible_cells')]
               + ['depth' + str(d) + '_' + k for d in Q.DEPTH_SUPPORT for k in ('cells', 'common_mass')]
               + ['common_mass', 'common_support'] + [a + '_retained_mass' for a in Q.ARMS] + ['status'],
    'alpha': ALPHA_COLUMNS,
    'summary': ['species', 'introduced_component', 'representation', 'candidate_controls', 'severity_matched_controls',
                'common_depth_controls', 'supported_controls', 'status', 'positive_controls', 'negative_controls',
                'median_I_vs_H_percent', 'min_I_vs_H_percent', 'max_I_vs_H_percent'],
    'components': ['species', 'distance_km', 'range_state', 'component', 'records', 'observers', 'occupied_cells'],
    'coverage': ['species', 'distance_km', 'range_state', 'records', 'all_components', 'supported_components',
                 'supported_records', 'sparse_components', 'sparse_records'],
    'native_regions': ['species', 'native_region', 'records', 'observers', 'complement_records', 'complement_observers'],
    'replay': ['species', 'group', 'comparison', 'max_error'],
}


def benchmark():
    if hashlib.sha256(BENCHMARK.read_bytes()).hexdigest() != BENCHMARK_SHA:
        raise ValueError('PR282 artifact digest mismatch')
    with ZipFile(BENCHMARK) as z:
        if z.testzip() is not None:
            raise ValueError('PR282 artifact CRC failure')
        receipt = json.loads(z.read('receipt.json'))
        assert receipt['status'] == 'COMPLETE' and receipt['aggregate_only'] and receipt['source'] == 161089
        assert set(z.namelist()) == {'receipt.json'} | {k + '.csv' for k in receipt['rows']}
        frames = {name: pd.read_csv(z.open(name + '.csv')) for name in receipt['rows']}
        for name, frame in frames.items():
            assert len(frame) == receipt['rows'][name], name
    old = {k: frames[k] for k in ('support', 'components', 'coverage')}
    old['support'] = old['support'][(old['support'].weight == 'record') & (old['support'].hdr == .95)]
    for key in ('components', 'coverage'):
        old[key] = old[key][old[key].distance_km == 500]
    assert not old['support'].duplicated(['species', 'comparison', 'distance_km', 'target_group']).any()
    return old


def compare_table(actual, expected, keys, columns):
    """Roster and integer count equality, never approximate or drop mismatches."""
    a = pd.DataFrame(actual).set_index(keys)[columns].sort_index()
    b = expected.set_index(keys)[columns].sort_index()
    pd.testing.assert_frame_equal(a, b, check_dtype=False, check_exact=True)


def replay_membership(pc, indices):
    w = np.full(len(indices), 1 / len(indices))
    lo, _, _, mask, _, mass = U.hdr(pc[indices], w)
    mem = Q.membership(pc, lo, mask)
    Q.close(float(w @ mem[indices]), mass)
    return mem


def species(sp, sn, si, x0, x1, old, out):
    n, m = len(sn), len(si)
    assert (n, m) == SOURCE_COUNTS[sp]
    frame = pd.concat((sn, si), ignore_index=True)
    assert frame.obs_id.is_unique and frame.user_id.notna().all() and frame.tdwg_level3_code.notna().all()
    assert sn.range_state.eq('native').all() and si.range_state.eq('introduced').all()
    observer = frame.user_id.astype(str).to_numpy()
    native, intro = np.arange(n), np.arange(n, n + m)
    assert not np.intersect1d(native, intro).size
    y0, y1 = F.zscale(sn[R.cols()].to_numpy(float), si[R.cols()].to_numpy(float))
    y = np.vstack((y0, y1))
    assert tuple(C.TRAITS) == ('chroma', 'angle', 'outline')
    cut = np.quantile(y0, [.2, .8], axis=0)
    states = np.ravel_multi_index(C.labels(y, cut).T, (3, 3, 3))
    pc0, pc1, _ = U.pca3(x0, x1)
    pc, xx = np.vstack((pc0, pc1)), np.vstack((x0, x1))
    mu, sd = sn[list(C.AXES)].to_numpy(float).mean(0), sn[list(C.AXES)].to_numpy(float).std(0)
    Q.close(xx, (frame[list(C.AXES)].to_numpy(float) - mu) / sd)
    partitions = {}
    for name, features in (('PC3', pc), ('original5', xx)):
        boundaries = np.quantile(features[:n], [.2, .4, .6, .8], axis=0)[[0, 3]]
        partitions[name] = C.bin_codes(features, boundaries)
        for axis in range(features.shape[1]):
            for q, value in zip((.2, .8), boundaries[:, axis]):
                out['cutpoints'].append(dict(species=sp, domain='climate', representation=name, axis=axis + 1, quantile=q, cutpoint=float(value)))
    for axis, trait in enumerate(C.TRAITS):
        for q, value in zip((.2, .8), cut[:, axis]):
            out['cutpoints'].append(dict(species=sp, domain='trait', representation=trait, axis=axis + 1, quantile=q, cutpoint=float(value)))
    introduced_groups = None
    local_components, local_coverage = [], []
    for label, ix in (('native', native), ('introduced', intro)):
        groups, rows, coverage = Q.partition(sp, label, ix, frame, observer)
        local_components.extend(rows)
        local_coverage.append(coverage)
        if label == 'introduced':
            introduced_groups = groups
    compare_table(local_components, old['components'][old['components'].species == sp],
                  ['species', 'distance_km', 'range_state', 'component'], ['records', 'observers', 'occupied_cells'])
    compare_table(local_coverage, old['coverage'][old['coverage'].species == sp],
                  ['species', 'distance_km', 'range_state'],
                  ['records', 'all_components', 'supported_components', 'supported_records', 'sparse_components', 'sparse_records'])
    out['components'].extend(local_components)
    out['coverage'].extend(local_coverage)
    previous = old['support'][old['support'].species == sp]
    held = previous[previous.comparison == 'native_leave_region_out'].set_index('target_group')
    introduced_old = previous[(previous.comparison == 'introduced_component') & (previous.distance_km == 500)].set_index('target_group')
    assert held.index.is_unique and introduced_old.index.is_unique
    assert set(introduced_groups) == set(introduced_old.index)
    region = frame.tdwg_level3_code.astype(str).to_numpy()
    source_regions = set(region[native])
    if not set(held.index).issubset(source_regions):
        raise ValueError('frozen native region absent from current S2 cohort')
    # Reference roster is frozen by PR282; unmatched tiny/source regions remain
    # in every R complement and are accounted for, not silently discarded.
    outside = native[~np.isin(region[native], held.index.to_numpy())]
    meta = dict(species=sp, native_regions=len(held), introduced_components=len(introduced_groups),
                candidate_triplets=len(held) * len(introduced_groups),
                source_native_regions=len(source_regions), frozen_roster_excluded_regions=len(source_regions - set(held.index)),
                frozen_roster_excluded_records=len(outside))
    whole_mem = replay_membership(pc, native)
    profiles_i = {}
    for gid, ix in introduced_groups.items():
        oldrow = introduced_old.loc[gid]
        assert (len(ix), len(np.unique(observer[ix]))) == (int(oldrow.target_records), int(oldrow.target_observers))
        assert int(oldrow.reference_records) == n
        error = abs(float(np.mean(1 - whole_mem[ix])) - oldrow.exterior_mass)
        assert error <= Q.TOL, (sp, gid, 'original full-native severity', error)
        out['replay'].append(dict(species=sp, group=gid, comparison='introduced_vs_full_native', max_error=error))
        for name, (code, k) in partitions.items():
            profiles_i[(name, gid)] = Q.count_profile(code[ix], states[ix], observer[ix], k)
    for h in sorted(held.index):
        H = native[region[native] == h]
        rest = native[region[native] != h]
        assert not np.intersect1d(H, rest).size and len(H) + len(rest) == n
        oldrow = held.loc[h]
        actual = (len(H), len(rest), len(np.unique(observer[H])), len(np.unique(observer[rest])))
        expected = tuple(int(oldrow[x]) for x in ('target_records', 'reference_records', 'target_observers', 'reference_observers'))
        if actual != expected:
            raise ValueError(('native region/complement roster mismatch', sp, h, actual, expected))
        out['native_regions'].append(dict(species=sp, native_region=h, records=len(H), observers=actual[2], complement_records=len(rest), complement_observers=actual[3]))
        mem = replay_membership(pc, rest)
        severity_h = float(np.mean(1 - mem[H]))
        error = max(abs(severity_h - oldrow.exterior_mass), abs(float(mem[rest].mean()) - oldrow.native_core_mass))
        assert error <= Q.TOL, (sp, h, 'same-complement HDR replay', error)
        out['replay'].append(dict(species=sp, group=h, comparison='native_leave_region_out', max_error=error))
        profile_hr = {}
        for name, (code, k) in partitions.items():
            profile_hr[name] = {a: Q.count_profile(code[ix], states[ix], observer[ix], k) for a, ix in (('H', H), ('R', rest))}
        for gid, ix in introduced_groups.items():
            severity_i = float(np.mean(1 - mem[ix]))
            for name in REPRESENTATIONS:
                key = dict(species=sp, introduced_component=gid, native_region=h, representation=name)
                row, values = Q.triplet_alpha(dict(I=profiles_i[(name, gid)], **profile_hr[name]), severity_i, severity_h)
                out['support'].append(dict(**key, **row))
                if values is not None:
                    out['alpha'].append(dict(**key, **values))
        print(sp, 'completed native region', h, flush=True)
    return meta


def summarize(support, alpha):
    rows = []
    for keys, g in support.groupby(['species', 'introduced_component', 'representation'], sort=True):
        a = alpha
        for column, value in zip(('species', 'introduced_component', 'representation'), keys):
            a = a[a[column] == value]
        n = len(a)
        row = dict(zip(('species', 'introduced_component', 'representation'), keys),
                   candidate_controls=len(g), severity_matched_controls=int(g.severity_match.sum()),
                   common_depth_controls=int(g.common_support.sum()), supported_controls=n,
                   status='descriptive_calibrated' if n >= Q.MIN_CONTROLS else 'insufficient_native_controls',
                   positive_controls=int((a.I_minus_H > Q.TOL).sum()), negative_controls=int((a.I_minus_H < -Q.TOL).sum()))
        # Keep sparse individual contrasts in alpha.csv; do not rescue calibration.
        for statistic in ('median', 'min', 'max'):
            row[statistic + '_I_vs_H_percent'] = float(getattr(a.I_vs_H_percent, statistic)()) if n >= Q.MIN_CONTROLS else np.nan
        rows.append(row)
    return pd.DataFrame(rows)


def self_test():
    Q.self_test()
    assert T is U.T and A is U.A and F is U.F and R is U.R and N is U.N
    assert U.G.STEP == Q.STEP and U.G.H == Q.BANDWIDTH and U.P == .95
    rng = np.random.default_rng(329)
    x = rng.normal(size=(80, 3))
    w = np.full(len(x), 1 / len(x))
    lo, _, _, mask, _, mass = U.hdr(x, w)
    Q.close(w @ Q.membership(x, lo, mask), mass)
    assert not Q.membership(x + 100, lo, mask).any()
    # Original thresholds are exact and labels remain exclusive at ties.
    cut = np.array([[-1., -1., -1.], [1., 1., 1.]])
    a = np.array([[-1., 0., 1.], [-2., 2., 0.]])
    np.testing.assert_array_equal(C.labels(a, cut), [[1, 1, 1], [0, 2, 1]])
    code, k = C.bin_codes(a, cut)
    assert k == 27 and len(code) == 2
    print('PASS current-branch HDR adjoint and frozen-boundary integration')


def main():
    self_test()
    old = benchmark()
    OUT.mkdir(parents=True, exist_ok=False)
    # T.cohort may write inherited diagnostic receipts; keep those private.
    T.OUT = A.ROOT / 'private/regional_cohort_checks'
    T.OUT.mkdir(parents=True, exist_ok=False)
    auth = A.authority_source((A.ROOT / 'private/authority350.zip').read_bytes())
    wild = pd.read_csv(A.ROOT / 'private/focal_wild.csv.gz', dtype={'obs_id': str, 'user_id': str}, low_memory=False)
    assert len(wild) == 297622 and wild.obs_id.is_unique and wild.user_id.notna().all()
    wild['_cell'] = A.angular_cells(wild.latitude, wild.longitude)
    ref_ids = wild.sort_values('obs_id').drop_duplicates(['taxon_name', 'range_state', '_cell', 'user_id']).obs_id
    assert len(ref_ids) == 144178
    land = A.background_mesh(auth)
    wild, land, _ = A.apply_original_five_CHELSA(wild, land, source_meta=Path('analysis/v4/environment_source_metadata.json'), work=A.ROOT / 'private/rasters')
    measured = A.load_three_axis(A.ROOT / 'private/original-measured.csv.gz')
    wild = wild.drop(columns=[k for k in measured if k != 'obs_id'], errors='ignore').merge(measured, on='obs_id', how='left', validate='one_to_one')
    out = {k: [] for k in (*OUTPUTS, 'cutpoints')}
    inventory, source = [], 0
    if set(wild.taxon_name.unique()) != set(SOURCE_COUNTS):
        raise ValueError('unexpected focal species roster')
    for sp, g in wild.groupby('taxon_name', sort=True):
        env, _ = N._background_species_audit(auth, land.dropna(subset=list(N.VARIABLES)), sp, land)
        sn, si, _, x0, x1 = T.cohort(sp, g.sort_values('obs_id', kind='stable'), env, ref_ids)
        inventory.append(species(sp, sn, si, x0, x1, old, out))
        source += len(sn) + len(si)
    assert source == 161089
    frames = {k: pd.DataFrame(out[k]) for k in OUTPUTS if k != 'summary'}
    frames['alpha'] = pd.DataFrame(out['alpha'], columns=ALPHA_COLUMNS)
    frames['summary'] = summarize(frames['support'], frames['alpha'])
    expected = sum(r['candidate_triplets'] for r in inventory) * len(REPRESENTATIONS)
    assert len(frames['support']) == expected and not frames['support'].duplicated(CASE).any()
    assert len(frames['alpha']) == int(frames['support'].status.eq('descriptive').sum())
    assert not frames['alpha'].duplicated(CASE).any()
    forbidden = {'obs_id', 'user_id', 'latitude', 'longitude', 'cell', 'cell_id', 'state', 'state_counts', 'counts', 'photo_id', 'observer_id'}
    for name, frame in frames.items():
        assert not forbidden & set(frame.columns)
        assert set(frame.columns) == set(SCHEMAS[name]), name
        frame.to_csv(OUT / (name + '.csv'), index=False, float_format='%.17g')
    receipt = dict(status='COMPLETE', source=source, aggregate_only=True, rows={k: len(v) for k, v in frames.items()},
                   benchmark_sha256=BENCHMARK_SHA, inventory=inventory, derived_triplets=expected // len(REPRESENTATIONS),
                   depth=Q.DEPTH, diagnostic_depths=list(Q.DEPTH_SUPPORT), min_observers=Q.MIN_OBSERVERS,
                   severity_caliper=Q.CALIPER, min_native_controls=Q.MIN_CONTROLS, geographic_distance_km=500,
                   native_HDR=.95, bandwidth=Q.BANDWIDTH, quadrature_step=Q.STEP, weight='record',
                   representations=list(REPRESENTATIONS), resolution='coarse', primary_representation='PC3',
                   trait_order=list(C.TRAITS), trait_cut_quantiles=[.2, .8], climate_cut_quantiles=[.2, .8],
                   fixed_cutpoints=out['cutpoints'],
                   common_reference_for_severity=True, coarse_bin_matching_not_continuous=True,
                   native_held_region_in_frozen_descriptive_coordinates=True, out_of_sample_validation=False,
                   estimand='E finite-roster plug-in H_alpha at 20 distinct records; exp(E H), not E exp(H)',
                   native_controls_are_not_independent=True, new_pvalues=0, raw_exports=False,
                   max_replay_error=float(frames['replay'].max_error.max()),
                   github_sha=os.environ.get('GITHUB_SHA'), code_sha256={p.name: hashlib.sha256(p.read_bytes()).hexdigest() for p in (Path(__file__), Path(Q.__file__))},
                   csv_sha256={name: hashlib.sha256((OUT / (name + '.csv')).read_bytes()).hexdigest() for name in OUTPUTS})
    (OUT / 'receipt.json').write_text(json.dumps(receipt, indent=2, allow_nan=False) + '\n')
    assert set(p.name for p in OUT.iterdir()) == {n + '.csv' for n in OUTPUTS} | {'receipt.json'}
    print(json.dumps({'status': receipt['status'], 'source': source, 'rows': receipt['rows'], 'derived_triplets': receipt['derived_triplets']}), flush=True)


def verify():
    """Public-only inventory, full candidate roster and arithmetic verification."""
    assert set(p.name for p in OUT.iterdir()) == {n + '.csv' for n in OUTPUTS} | {'receipt.json'}
    receipt = json.loads((OUT / 'receipt.json').read_text())
    assert receipt['status'] == 'COMPLETE' and receipt['source'] == 161089 and receipt['aggregate_only']
    assert receipt['benchmark_sha256'] == BENCHMARK_SHA and receipt['depth'] == 20
    assert receipt['severity_caliper'] == .10 and receipt['min_native_controls'] == 3 and receipt['min_observers'] == 10
    assert receipt['representations'] == list(REPRESENTATIONS) and receipt['resolution'] == 'coarse'
    assert receipt['trait_order'] == ['chroma', 'angle', 'outline'] and receipt['weight'] == 'record'
    assert receipt['common_reference_for_severity'] and receipt['coarse_bin_matching_not_continuous']
    assert receipt['native_held_region_in_frozen_descriptive_coordinates'] and receipt['out_of_sample_validation'] is False
    assert receipt['raw_exports'] is False and receipt['new_pvalues'] == 0
    assert len(receipt['fixed_cutpoints']) == 44
    frames = {}
    for name in OUTPUTS:
        path = OUT / (name + '.csv')
        assert hashlib.sha256(path.read_bytes()).hexdigest() == receipt['csv_sha256'][name], name
        frame = pd.read_csv(path)
        assert set(frame.columns) == set(SCHEMAS[name]) and len(frame) == receipt['rows'][name], name
        frames[name] = frame
    s, a, regions, components = (frames[k] for k in ('support', 'alpha', 'native_regions', 'components'))
    assert not s.duplicated(CASE).any() and not a.duplicated(CASE).any()
    assert not regions.duplicated(['species', 'native_region']).any()
    assert not components.duplicated(['species', 'range_state', 'component']).any()
    candidate_keys = set()
    for sp, (native_n, intro_n) in SOURCE_COUNTS.items():
        hh = regions[regions.species == sp]
        ii = components[(components.species == sp) & (components.range_state == 'introduced')]
        assert len(hh) and len(ii)
        assert ((hh.records + hh.complement_records) == native_n).all()
        for h in hh.native_region:
            for i in ii.component:
                for rep in REPRESENTATIONS:
                    candidate_keys.add((sp, i, h, rep))
        inv = [r for r in receipt['inventory'] if r['species'] == sp]
        assert len(inv) == 1 and inv[0]['native_regions'] == len(hh) and inv[0]['introduced_components'] == len(ii)
        assert inv[0]['candidate_triplets'] == len(hh) * len(ii)
        for label, total in (('native', native_n), ('introduced', intro_n)):
            cov = frames['coverage'][(frames['coverage'].species == sp) & (frames['coverage'].range_state == label)]
            assert len(cov) == 1 and int(cov.records.iloc[0]) == total
            cc = components[(components.species == sp) & (components.range_state == label)]
            assert int(cc.records.sum()) == int(cov.supported_records.iloc[0])
            assert int(cov.supported_records.iloc[0] + cov.sparse_records.iloc[0]) == total
            assert int(cov.supported_components.iloc[0]) == len(cc)
    assert set(map(tuple, s[CASE].to_numpy())) == candidate_keys
    assert len(candidate_keys) == receipt['derived_triplets'] * len(REPRESENTATIONS)
    numeric = s.select_dtypes(include=np.number)
    assert np.isfinite(numeric.to_numpy()).all()
    Q.close(s.severity_gap, abs(s.severity_I - s.severity_H))
    np.testing.assert_array_equal(s.severity_match, s.severity_gap <= Q.CALIPER + 1e-12)
    np.testing.assert_array_equal(s.common_support, s.common_mass > 0)
    Q.close(s.common_mass, s.depth20_common_mass)
    assert s.depth.eq(Q.DEPTH).all()
    expected_status = np.where(s.severity_match & s.common_support, 'descriptive', np.where(s.severity_match, 'no_three_way_depth_support', 'severity_mismatch'))
    np.testing.assert_array_equal(s.status, expected_status)
    assert (s.common_mass >= 0).all() and (s.common_mass <= 1 + Q.TOL).all()
    for arm in Q.ARMS:
        assert (s[arm + '_retained_mass'] >= s.common_mass - Q.TOL).all()
        assert (s[arm + '_retained_mass'] <= 1 + Q.TOL).all()
    for d, e in ((20, 50), (50, 100)):
        assert (s['depth' + str(d) + '_cells'] >= s['depth' + str(e) + '_cells']).all()
        assert (s['depth' + str(d) + '_common_mass'] >= s['depth' + str(e) + '_common_mass'] - Q.TOL).all()
    assert set(map(tuple, a[CASE].to_numpy())) == set(map(tuple, s.loc[s.status == 'descriptive', CASE].to_numpy()))
    if len(a):
        assert np.isfinite(a[ALPHA_COLUMNS[len(CASE):]].to_numpy()).all()
        for arm in Q.ARMS:
            h = a['H_alpha_' + arm]
            assert (h >= -Q.TOL).all() and (h <= np.log(20) + Q.TOL).all()
            Q.close(np.exp(h), a['D1_alpha_' + arm])
        Q.close(a.I_minus_R, a.H_alpha_I - a.H_alpha_R)
        Q.close(a.H_minus_R, a.H_alpha_H - a.H_alpha_R)
        Q.close(a.I_minus_H, a.H_alpha_I - a.H_alpha_H)
        Q.close(a.I_minus_R - a.H_minus_R, a.I_minus_H)
        Q.close(a.I_vs_H_percent, 100 * np.expm1(a.I_minus_H))
    recalc = summarize(s, a)
    pd.testing.assert_frame_equal(frames['summary'][recalc.columns], recalc, check_dtype=False, check_exact=False, rtol=0, atol=Q.TOL)
    assert np.isfinite(frames['replay'].max_error).all() and frames['replay'].max_error.between(0, Q.TOL).all()
    Q.close(frames['replay'].max_error.max(), receipt['max_replay_error'])
    print('PASS public-only regional roster, schemas, support, exact-alpha identities, checksums and replay')


if __name__ == '__main__':
    if sys.argv[1:] == ['--self-test']:
        self_test()
    elif sys.argv[1:] == ['--verify']:
        verify()
    elif sys.argv[1:]:
        raise ValueError('only --self-test or --verify is supported')
    else:
        main()
