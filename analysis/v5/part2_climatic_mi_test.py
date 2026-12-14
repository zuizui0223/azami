"""Frozen observer-free regional test of climatic phenotype correspondence.

The null-centred information J is a finite-observation-design statistic, not
an exactly unbiased estimate of population mutual information. Geographic
block resampling supplies conditional uncertainty, not record permutations.
Only aggregate results leave the protected source-restoration environment.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import os
from pathlib import Path
from zipfile import ZipFile

import numpy as np
import pandas as pd

try:
    from . import part2_climatic_mi_core as M
except ImportError:
    import part2_climatic_mi_core as M

SPECIES = ('Cirsium arvense', 'Cirsium vulgare')
COUNTS = {'Cirsium arvense': (45875, 40577), 'Cirsium vulgare': (30560, 44077)}
NATIVE_REGION_COUNTS = {'Cirsium arvense': 71, 'Cirsium vulgare': 57}
MIN_RECORDS = 20
MIN_CELLS = 2
MIN_COMPONENT_RECORDS = 100
MIN_CONTROLS = 3
MIN_REGIONS = 3
CALIPER = .10
NULL_DRAWS = 8192
BOOTSTRAPS = 999
BOOT_NULL_DRAWS = 512
BLOCK_DEGREES = 5
MC_GUARD = 6
BASE_SEED = 2026121407
REFERENCE_SHA = 'a30f12a6e78fc4ae59c97775c45007188b66e7944292370ce9108ffac3c09b1f'
KEY = ['species', 'introduced_component', 'native_region']
TABLES = ('support', 'components', 'native_regions', 'replay', 'information',
          'bootstrap_triplets', 'regions', 'species', 'bootstrap_regions', 'bootstrap_species')
FORBIDDEN = {'obs_id', 'photo_id', 'user_id', 'observer_id', 'latitude', 'longitude',
             'observed_on', 'record_index', 'state_counts', 'chroma', 'angle', 'outline'}


def digest(raw):
    return hashlib.sha256(raw).hexdigest()


def seed(*parts):
    raw = '|'.join(map(str, (BASE_SEED, *parts))).encode()
    return int.from_bytes(hashlib.sha256(raw).digest()[:8], 'little')


def json_safe(value):
    if isinstance(value, dict):
        return {str(k): json_safe(v) for k, v in value.items()}
    if isinstance(value, (list, tuple, np.ndarray)):
        return [json_safe(v) for v in value]
    if isinstance(value, (float, np.floating)):
        return float(value) if np.isfinite(value) else '+infinity' if value > 0 else '-infinity' if value < 0 else 'undefined'
    if isinstance(value, np.integer):
        return int(value)
    if isinstance(value, np.bool_):
        return bool(value)
    return value


def write_json(path, value):
    path.write_text(json.dumps(json_safe(value), ensure_ascii=False, indent=2, allow_nan=False) + '\n')


def count_profile(codes):
    codes = np.asarray(codes, int)
    if codes.ndim != 1 or not len(codes) or (codes < 0).any() or (codes >= 27).any():
        raise ValueError('Invalid climate profile')
    n = np.bincount(codes, minlength=27)
    return dict(n=n, p=n / len(codes), total=len(codes))


def climate_support(profiles, severity_i, severity_h):
    """Support is calculated without phenotype states or observer inputs."""
    if set(profiles) != {'I', 'H', 'R'} or not np.isfinite([severity_i, severity_h]).all():
        raise ValueError('Invalid triplet climate profiles or severities')
    keep = np.logical_and.reduce([p['n'] >= MIN_RECORDS for p in profiles.values()])
    base = np.minimum.reduce([p['p'] for p in profiles.values()])
    mass = float(base[keep].sum())
    w = base[keep] / mass if mass > 0 else np.empty(0)
    gap = float(abs(severity_i - severity_h))
    match = gap <= CALIPER + 1e-12
    enough = int(keep.sum()) >= MIN_CELLS
    row = dict(severity_I=float(severity_i), severity_H=float(severity_h),
               severity_gap=gap, severity_match=match, shared_cells=int(keep.sum()),
               common_mass=mass, eligible=bool(match and enough),
               status='eligible' if match and enough else 'severity_mismatch' if not match else 'fewer_than_two_shared_cells',
               common_climate_entropy=float(-np.sum(w*np.log(w))) if len(w) else np.nan)
    for arm, p in profiles.items():
        row.update({arm+'_records': p['total'], arm+'_supported_cells': int((p['n'] >= MIN_RECORDS).sum()),
                    arm+'_retained_records': int(p['n'][keep].sum()), arm+'_retained_mass': float(p['p'][keep].sum()),
                    arm+'_min_cell_records': int(p['n'][keep].min()) if enough else np.nan})
    return row, keep, w


def geography_blocks(frame):
    lat = frame.latitude.to_numpy(float)
    lon = frame.longitude.to_numpy(float)
    if not np.isfinite(lat).all() or not np.isfinite(lon).all() or (abs(lat) > 90).any() or (abs(lon) > 180).any():
        raise ValueError('Invalid geography')
    rows = np.minimum(np.floor((lat+90)/BLOCK_DEGREES).astype(int), 35)
    cols = np.floor(((lon+180) % 360)/BLOCK_DEGREES).astype(int)
    return rows*72 + cols


def introduced_partition(Q, species, indices, frame):
    labels, occupied = Q.occupied_components(frame.latitude.to_numpy(float)[indices],
                                            frame.longitude.to_numpy(float)[indices], 500)
    groups, rows = {}, []
    for label in np.unique(labels):
        local = np.flatnonzero(labels == label)
        ix = indices[local]
        name = f'I{int(label)+1:03d}'
        supported = len(ix) >= MIN_COMPONENT_RECORDS
        if supported:
            groups[name] = ix
        rows.append(dict(species=species, introduced_component=name, records=len(ix),
                         occupied_half_degree_cells=len(np.unique(occupied[local])),
                         record_supported=supported, distance_km=500))
    if sum(r['records'] for r in rows) != len(indices):
        raise ValueError('Introduced component accounting failure')
    return groups, rows


def prior_reference(path):
    if digest(path.read_bytes()) != REFERENCE_SHA:
        raise ValueError('PR329 reference digest mismatch')
    with ZipFile(path) as z:
        if z.testzip() is not None:
            raise ValueError('PR329 reference CRC mismatch')
        receipt = json.loads(z.read('receipt.json'))
        if receipt['status'] != 'COMPLETE' or not receipt['aggregate_only'] or receipt['source'] != 161089:
            raise ValueError('PR329 reference is incomplete')
        # Deliberately do not read alpha.csv or any trait-effect results.
        old = {name: pd.read_csv(z.open(name+'.csv')) for name in ('support', 'components', 'native_regions')}
    old['support'] = old['support'].loc[old['support'].representation.eq('PC3')].copy()
    if len(old['support']) != 342 or old['support'].duplicated(KEY).any():
        raise ValueError('PR329 comparison roster changed')
    return old


def prepare_species(species, joint, Q, U, old):
    source = joint.loc[joint.taxon_name.eq(species)]
    sn = source.loc[source.range_state.eq('native')].sort_values('obs_id', kind='stable')
    si = source.loc[source.range_state.eq('introduced')].sort_values('obs_id', kind='stable')
    n, m = len(sn), len(si)
    if (n, m) != COUNTS[species]:
        raise ValueError('Joint-valid range cohort changed')
    frame = pd.concat((sn, si), ignore_index=True)
    if not frame.obs_id.is_unique or 'user_id' in frame or frame.tdwg_level3_code.isna().any():
        raise ValueError('Unexpected source identity, observer field or missing region')
    native, intro = np.arange(n), np.arange(n, n+m)
    climate = frame[list(U.A.AXES)].to_numpy(float)
    mu, sd = climate[:n].mean(0), climate[:n].std(0)
    if not np.isfinite(climate).all() or (sd <= 0).any():
        raise ValueError('Original joint-valid cohort lacks finite, variable climate axes')
    x = (climate-mu)/sd
    pn, pi, explained = U.pca3(x[:n], x[n:])
    pc = np.vstack((pn, pi))
    cut = np.quantile(pn, [.2, .8], axis=0)
    codes = np.ravel_multi_index(tuple(np.searchsorted(cut[:, j], pc[:, j], side='right') for j in range(3)), (3, 3, 3))
    groups, component_rows = introduced_partition(Q, species, intro, frame)
    names = frame.tdwg_level3_code.astype(str).to_numpy()
    h_names = sorted(set(names[native]))
    if len(h_names) != NATIVE_REGION_COUNTS[species]:
        raise ValueError('All-native TDWG3 roster changed')
    old_support = old['support'].loc[old['support'].species.eq(species)].set_index(['introduced_component', 'native_region'])
    old_native = old['native_regions'].loc[old['native_regions'].species.eq(species)].set_index('native_region')
    old_comp = old['components'].loc[old['components'].species.eq(species) & old['components'].range_state.eq('introduced')].set_index('component')
    for name, row in old_comp.iterrows():
        if name not in groups or len(groups[name]) != int(row.records):
            raise ValueError('Old introduced component does not replay')
    support, native_rows, replay, cases = [], [], [], []
    p_i = {name: count_profile(codes[ix]) for name, ix in groups.items()}
    for h in h_names:
        H, R = native[names[native] == h], native[names[native] != h]
        native_rows.append(dict(species=species, native_region=h, records=len(H), complement_records=len(R),
                                in_legacy_roster=h in old_native.index))
        if h in old_native.index:
            r = old_native.loc[h]
            if (len(H), len(R)) != (int(r.records), int(r.complement_records)):
                raise ValueError('Old native/control complement records do not replay')
        lo, _, _, mask, _, mass = U.hdr(pc[R], np.full(len(R), 1/len(R)))
        membership = Q.membership(pc, lo, mask)
        np.testing.assert_allclose(membership[R].mean(), mass, rtol=0, atol=1e-8)
        severity_h = float((1-membership[H]).mean())
        p_h, p_r = count_profile(codes[H]), count_profile(codes[R])
        for gid, I in groups.items():
            key = dict(species=species, introduced_component=gid, native_region=h)
            severity_i = float((1-membership[I]).mean())
            row, keep, w = climate_support(dict(I=p_i[gid], H=p_h, R=p_r), severity_i, severity_h)
            support.append(dict(**key, **row))
            if (gid, h) in old_support.index:
                oldrow = old_support.loc[(gid, h)]
                error = max(abs(severity_i-oldrow.severity_I), abs(severity_h-oldrow.severity_H))
                if error > 1e-8 or (len(I), len(H), len(R)) != tuple(int(oldrow[a+'_records']) for a in ('I', 'H', 'R')):
                    raise ValueError(('PR329 climate replay failed', species, gid, h, error))
                replay.append(dict(**key, max_error=error, count_replay=True))
            if row['eligible']:
                cases.append(dict(key=key, indices=dict(I=I, H=H, R=R), keep=keep, weights=w))
        print(species, 'climate-only region completed', h, flush=True)
    if len(replay) != len(old_support):
        raise ValueError('Not every legacy triplet was replayed')
    return dict(species=species, frame=frame, native_records=n, codes=codes, cases=cases,
                support=support, components=component_rows, native_regions=native_rows, replay=replay,
                blocks=geography_blocks(frame), climate_axes=list(U.A.AXES),
                climate_cutpoints=cut, native_climate_mean=mu, native_climate_sd=sd,
                climate_PCA_variance_fraction=float(explained))


def state_counts(codes, states, indices):
    return np.bincount(codes[indices]*27+states[indices], minlength=27*27).reshape(27, 27)


def block_tensor(codes, states, indices, block_index, block_count):
    index = block_index[indices]*27*27 + codes[indices]*27 + states[indices]
    return np.bincount(index, minlength=block_count*27*27).reshape(block_count, 27, 27)


def fixed_median(values):
    """Column-wise medians of a fixed roster; an undefined member propagates."""
    values = np.asarray(values, float)
    if values.ndim != 2 or not len(values):
        raise ValueError('A nonempty fixed roster is required')
    good = np.isfinite(values).all(axis=0)
    answer = np.full(values.shape[1], np.nan)
    answer[good] = np.median(values[:, good], axis=0)
    return answer


def interval(central, lower, upper):
    central = np.asarray(central, float)
    return dict(bootstrap_replicates=len(central), defined_replicates=int(np.isfinite(central).sum()),
                undefined_replicates=int((~np.isfinite(central)).sum()),
                lower_05=M.conservative_quantile(lower, .05, side='lower'),
                upper_95=M.conservative_quantile(upper, .95, side='upper'))


def write_table(output, name, rows, empty_columns):
    frame = pd.DataFrame(rows) if rows else pd.DataFrame(columns=empty_columns)
    if set(frame.columns) & FORBIDDEN:
        raise ValueError('Forbidden individual-level output column')
    frame.to_csv(output/(name+'.csv'), index=False)
    return frame


def analyze_traits(prepared, output, trait_columns):
    physical_blocks = np.unique(np.concatenate([p['blocks'] for p in prepared]))
    K = len(physical_blocks)
    rng = np.random.default_rng(seed('global_geographic_blocks'))
    multiplicities = rng.multinomial(K, np.full(K, 1/K), size=BOOTSTRAPS)
    if multiplicities.shape != (BOOTSTRAPS, K) or not (multiplicities.sum(1) == K).all():
        raise ValueError('Invalid shared block draws')
    information, boot_rows, region_rows, boot_region_rows = [], [], [], []
    species_rows, boot_species_rows, trait_cuts = [], [], {}
    for p in prepared:
        species = p['species']
        values = p['frame'][trait_columns].to_numpy(float)
        if not np.isfinite(values).all():
            raise ValueError('Joint phenotype values are nonfinite')
        cut = np.quantile(values[:p['native_records']], [.2, .8], axis=0)
        labels = np.where(values < cut[0], 0, np.where(values > cut[1], 2, 1))
        states = np.ravel_multi_index(labels.T, (3, 3, 3))
        trait_cuts[species] = cut
        code = p['codes']
        block_index = np.searchsorted(physical_blocks, p['blocks'])
        tensors, results, boots = {}, {}, {}
        for case in p['cases']:
            meta, keep, w = case['key'], case['keep'], case['weights']
            key = (meta['introduced_component'], meta['native_region'])
            row = dict(**meta, shared_cells=int(keep.sum()))
            point = {}
            for arm, ix in case['indices'].items():
                c = state_counts(code, states, ix)[keep]
                point[arm] = M.centered_mi(c, w, NULL_DRAWS, seed('point'))
                for name in ('raw', 'null_mean', 'null_sd', 'null_mcse', 'centered', 'records', 'occupied_trait_states'):
                    row[arm+'_'+name] = point[arm][name]
                retained = ix[np.isin(code[ix], np.flatnonzero(keep))]
                row[arm+'_geographic_blocks'] = len(np.unique(block_index[retained]))
                if arm in ('I', 'H'):
                    cache_key = (arm, key[0] if arm == 'I' else key[1])
                    if cache_key not in tensors:
                        tensors[cache_key] = block_tensor(code, states, ix, block_index, K)
            delta = point['I']['centered']-point['H']['centered']
            guard = MC_GUARD*(point['I']['null_mcse']+point['H']['null_mcse'])
            row.update(delta=delta, delta_raw=point['I']['raw']-point['H']['raw'],
                       delta_null_floor=point['I']['null_mean']-point['H']['null_mean'],
                       point_mc_guard=guard, point_lower=delta-guard, point_upper=delta+guard,
                       I_minus_R=point['I']['centered']-point['R']['centered'],
                       H_minus_R=point['H']['centered']-point['R']['centered'])
            np.testing.assert_allclose(row['I_minus_R']-row['H_minus_R'], delta, atol=1e-12, rtol=0)
            d = np.full(BOOTSTRAPS, np.nan)
            low, high = d.copy(), d.copy()
            ti = tensors[('I', key[0])][:, keep, :]
            th = tensors[('H', key[1])][:, keep, :]
            # Counts of a shared physical block receive the same multiplier
            # across species, complements, regions and every repeated arm.
            ci = np.einsum('bk,kec->bec', multiplicities, ti, optimize=True)
            ch = np.einsum('bk,kec->bec', multiplicities, th, optimize=True)
            for b in range(BOOTSTRAPS):
                if (ci[b].sum(1) == 0).any() or (ch[b].sum(1) == 0).any():
                    continue
                ni = M.centered_mi(ci[b], w, BOOT_NULL_DRAWS, seed('bootstrap_null', b))
                nh = M.centered_mi(ch[b], w, BOOT_NULL_DRAWS, seed('bootstrap_null', b))
                d[b] = ni['centered']-nh['centered']
                g = MC_GUARD*(ni['null_mcse']+nh['null_mcse'])
                low[b], high[b] = d[b]-g, d[b]+g
            row.update(interval(d, low, high))
            information.append(row)
            results[key], boots[key] = row, (d, low, high)
            boot_rows.extend(dict(**meta, replicate=b+1, defined=bool(np.isfinite(d[b])),
                                  delta=d[b], guarded_lower=low[b], guarded_upper=high[b]) for b in range(BOOTSTRAPS))
            print(species, 'MI triplet completed', key[0], key[1],
                  'defined spatial draws', row['defined_replicates'], flush=True)
        regional, regional_boot = {}, {}
        for component in (r['introduced_component'] for r in p['components'] if r['record_supported']):
            keys = sorted(key for key in results if key[0] == component)
            qualified = len(keys) >= MIN_CONTROLS
            meta = dict(species=species, introduced_component=component)
            rr = dict(**meta, eligible_native_controls=len(keys), qualified=qualified)
            if keys:
                rr.update(median_delta=float(np.median([results[k]['delta'] for k in keys])),
                          point_lower=float(np.median([results[k]['point_lower'] for k in keys])),
                          point_upper=float(np.median([results[k]['point_upper'] for k in keys])),
                          negative_controls=sum(results[k]['point_upper'] < 0 for k in keys),
                          positive_controls=sum(results[k]['point_lower'] > 0 for k in keys))
                rb = tuple(fixed_median(np.stack([boots[k][j] for k in keys])) for j in range(3))
                rr.update(interval(*rb))
                rr['status'] = ('lower_correspondence_supported' if rr['upper_95'] < 0 else
                                'higher_correspondence_supported' if rr['lower_05'] > 0 else
                                'insufficient_spatial_support' if not np.isfinite([rr['lower_05'], rr['upper_95']]).any()
                                else 'unresolved') if qualified else 'insufficient_native_controls'
                regional_boot[component] = rb
                boot_region_rows.extend(dict(**meta, replicate=b+1, defined=bool(np.isfinite(rb[0][b])),
                                             delta=rb[0][b], guarded_lower=rb[1][b], guarded_upper=rb[2][b]) for b in range(BOOTSTRAPS))
            else:
                rr.update(median_delta=np.nan, point_lower=np.nan, point_upper=np.nan,
                          negative_controls=0, positive_controls=0,
                          **interval(np.full(BOOTSTRAPS, np.nan), np.full(BOOTSTRAPS, np.nan), np.full(BOOTSTRAPS, np.nan)),
                          status='no_eligible_native_control')
            region_rows.append(rr)
            regional[component] = rr
        qualified_names = sorted(name for name, r in regional.items() if r['qualified'])
        sr = dict(species=species, introduced_components=len(regional), qualified_regions=len(qualified_names),
                  minimum_regions=MIN_REGIONS, candidate_triplets=len(p['support']), eligible_triplets=len(p['cases']))
        if qualified_names:
            sr.update(median_delta=float(np.median([regional[name]['median_delta'] for name in qualified_names])),
                      point_lower=float(np.median([regional[name]['point_lower'] for name in qualified_names])),
                      point_upper=float(np.median([regional[name]['point_upper'] for name in qualified_names])),
                      negative_regions=sum(regional[name]['point_upper'] < 0 for name in qualified_names),
                      positive_regions=sum(regional[name]['point_lower'] > 0 for name in qualified_names))
            sb = tuple(fixed_median(np.stack([regional_boot[name][j] for name in qualified_names])) for j in range(3))
            sr.update(interval(*sb))
            boot_species_rows.extend(dict(species=species, replicate=b+1, defined=bool(np.isfinite(sb[0][b])),
                                          delta=sb[0][b], guarded_lower=sb[1][b], guarded_upper=sb[2][b]) for b in range(BOOTSTRAPS))
        else:
            sr.update(median_delta=np.nan, point_lower=np.nan, point_upper=np.nan,
                      negative_regions=0, positive_regions=0,
                      **interval(np.full(BOOTSTRAPS, np.nan), np.full(BOOTSTRAPS, np.nan), np.full(BOOTSTRAPS, np.nan)))
        sr['decision'] = ('insufficient_introduced_regions' if len(qualified_names) < MIN_REGIONS else
                          'lower_correspondence_supported' if sr['negative_regions'] > len(qualified_names)/2 and sr['upper_95'] < 0 else
                          'opposite_direction_supported' if sr['positive_regions'] > len(qualified_names)/2 and sr['lower_05'] > 0 else
                          'insufficient_spatial_support' if not np.isfinite([sr['lower_05'], sr['upper_95']]).any()
                          else 'unresolved')
        species_rows.append(sr)
    write_table(output, 'information', information, KEY+['delta', 'delta_raw', 'delta_null_floor', 'I_minus_R', 'H_minus_R'])
    write_table(output, 'bootstrap_triplets', boot_rows, KEY+['replicate', 'defined', 'delta', 'guarded_lower', 'guarded_upper'])
    write_table(output, 'regions', region_rows, ['species', 'introduced_component', 'eligible_native_controls', 'qualified', 'median_delta', 'status'])
    write_table(output, 'bootstrap_regions', boot_region_rows, ['species', 'introduced_component', 'replicate', 'defined', 'delta', 'guarded_lower', 'guarded_upper'])
    write_table(output, 'species', species_rows, ['species', 'qualified_regions', 'decision'])
    write_table(output, 'bootstrap_species', boot_species_rows, ['species', 'replicate', 'defined', 'delta', 'guarded_lower', 'guarded_upper'])
    return dict(physical_geographic_blocks=K, bootstrap_draw_hash=digest(multiplicities.astype('<i8').tobytes()),
                trait_columns=trait_columns, native_trait_cutpoints=trait_cuts, species_decisions=species_rows,
                shared_two_species_lower_correspondence=all(r['decision'] == 'lower_correspondence_supported' for r in species_rows))


def self_test():
    result = M.self_test()
    two = count_profile([0]*20 + [1]*20)
    three = count_profile([0]*30 + [1]*30 + [2]*10)
    row, keep, w = climate_support(dict(I=two, H=two, R=three), .2, .3)
    assert row['eligible'] and row['shared_cells'] == 2
    np.testing.assert_allclose(w, [.5, .5])
    assert not climate_support(dict(I=two, H=two, R=three), .2, .30001)[0]['eligible']
    one = count_profile([0]*20 + [1]*19)
    assert not climate_support(dict(I=two, H=one, R=three), .2, .2)[0]['eligible']
    got = fixed_median([[1, 2, np.nan], [3, 4, 5]])
    np.testing.assert_allclose(got, [2, 3, np.nan], equal_nan=True)
    f = pd.DataFrame(dict(latitude=[0., 0., 90.], longitude=[180., -180., 179.]))
    b = geography_blocks(f)
    assert b[0] == b[1] and b[-1] < 36*72
    # Shared physical block construction agrees with direct weighted records.
    c = np.array([0, 0, 1, 1]); s = np.array([0, 1, 0, 1]); g = np.array([0, 1, 0, 1])
    tensor = block_tensor(c, s, np.arange(4), g, 2)
    direct = np.zeros((27, 27), int)
    for i in range(4):
        direct[c[i], s[i]] += [3, 2][g[i]]
    np.testing.assert_array_equal(np.einsum('k,kec->ec', [3, 2], tensor), direct)
    return dict(core=result, integration='PASS support gates, no thinning, fixed missing roster, antimeridian and block accounting')


def verify(output):
    receipt = json.loads((output/'receipt.json').read_text())
    expected = {n+'.csv' for n in TABLES} | {'receipt.json', 'preflight.json'}
    if {p.name for p in output.iterdir()} != expected:
        raise ValueError('Unexpected artifact contents')
    frames = {}
    for name in TABLES:
        path = output/(name+'.csv')
        frame = pd.read_csv(path)
        if set(frame.columns) & FORBIDDEN or len(frame) != receipt['tables'][name]['rows'] or digest(path.read_bytes()) != receipt['tables'][name]['sha256']:
            raise ValueError('Aggregate schema, row or digest verification failed: '+name)
        frames[name] = frame
    if digest((output/'preflight.json').read_bytes()) != receipt['preflight_sha256']:
        raise ValueError('Preflight digest changed after phenotype analysis')
    supported = set(map(tuple, frames['support'].loc[frames['support'].eligible, KEY].to_numpy()))
    estimated = set(map(tuple, frames['information'][KEY].to_numpy()))
    if supported != estimated or frames['information'].duplicated(KEY).any():
        raise ValueError('Eligible comparison set and computed comparison set differ')
    info = frames['information']
    if len(info):
        np.testing.assert_allclose(info.delta, info.delta_raw-info.delta_null_floor, atol=1e-12, rtol=0)
        np.testing.assert_allclose(info.delta, info.I_minus_R-info.H_minus_R, atol=1e-12, rtol=0)
        if len(frames['bootstrap_triplets']) != len(info)*BOOTSTRAPS:
            raise ValueError('Bootstrap roster changed')
    if receipt['status'] != 'COMPLETE' or not receipt['aggregate_only'] or receipt['observer_input']:
        raise ValueError('Invalid completion receipt')
    return dict(status='VERIFIED', tables={k: len(v) for k, v in frames.items()})


def main(args):
    print(json.dumps(self_test()), flush=True)
    from analysis.v5 import part2_coordinate_trait_distance as D
    from analysis.v5 import part2_coordinate_trait_inventory as INV
    from analysis.v4 import native_introduced_opportunity as SOURCE
    from analysis.v5 import jtnm_regional_alpha as Q
    from analysis.v5 import part2_unconditioned_niche_phenotype as U
    import scipy
    if U.G.STEP != .25 or U.G.H != .5 or U.P != .95:
        raise ValueError('Inherited climate HDR definition changed')
    args.output.mkdir(parents=True, exist_ok=False)
    old = prior_reference(args.reference)
    joint, source_counts, inconsistencies = D.restored_joint(args, INV, SOURCE)
    authority = SOURCE.authority_source(args.authority.read_bytes())
    land = U.A.background_mesh(authority)
    joint, land, climate_receipt = U.A.apply_original_five_CHELSA(
        joint, land, source_meta=Path('analysis/v4/environment_source_metadata.json'),
        work=args.original.parent/'rasters')
    del land, authority
    prepared = [prepare_species(sp, joint, Q, U, old) for sp in SPECIES]
    for name in ('support', 'components', 'native_regions', 'replay'):
        write_table(args.output, name, [row for p in prepared for row in p[name]], KEY)
    preflight = dict(status='SUPPORT_FIXED_BEFORE_INFORMATION_ESTIMATION', source_records=len(joint),
                     source_counts=source_counts, observer_input=False, thinning=False,
                     reference_sha256=REFERENCE_SHA, code_sha256=digest(Path(__file__).read_bytes()),
                     commit=os.environ.get('GITHUB_SHA', 'local'),
                     specification=dict(climate='native-standardized CHELSA 5 axes -> native PCA3, q20/q80, 27 cells',
                                        traits='native q20/q80 of chroma, image angle and outline, 27 states',
                                        minimum_records_per_cell=MIN_RECORDS, minimum_shared_cells=MIN_CELLS,
                                        severity_caliper=CALIPER, minimum_native_controls=MIN_CONTROLS,
                                        minimum_introduced_regions=MIN_REGIONS, minimum_component_records=MIN_COMPONENT_RECORDS,
                                        null_draws=NULL_DRAWS, spatial_bootstraps=BOOTSTRAPS,
                                        bootstrap_null_draws=BOOT_NULL_DRAWS, geographic_block_degrees=BLOCK_DEGREES,
                                        numerical_mc_guard=MC_GUARD, all_support_rosters_weights_cuts_fixed=True),
                     climate_basis={p['species']: {k: p[k] for k in ('climate_axes', 'climate_cutpoints', 'native_climate_mean',
                                                                   'native_climate_sd', 'climate_PCA_variance_fraction')} for p in prepared},
                     support={p['species']: dict(candidate_triplets=len(p['support']), eligible_triplets=len(p['cases']),
                                                introduced_components=sum(r['record_supported'] for r in p['components']),
                                                native_regions=len(p['native_regions']), replayed_legacy_triplets=len(p['replay'])) for p in prepared},
                     support_table_sha256=digest((args.output/'support.csv').read_bytes()))
    write_json(args.output/'preflight.json', preflight)
    print(json.dumps(json_safe(preflight['support'])), flush=True)
    if args.support_only:
        return
    # This boundary is deliberately after climate-only support has been saved.
    result = analyze_traits(prepared, args.output, [INV.TRAITS[name][0] for name in ('chroma', 'angle', 'outline')])
    tables = {name: dict(rows=len(pd.read_csv(args.output/(name+'.csv'))),
                        sha256=digest((args.output/(name+'.csv')).read_bytes())) for name in TABLES}
    receipt = dict(status='COMPLETE', aggregate_only=True, source_records=len(joint), observer_input=False,
                   source_counts=source_counts, source_metadata_inconsistencies=inconsistencies,
                   thinning=False, original_CHELSA_sources=climate_receipt, tables=tables,
                   preflight_sha256=digest((args.output/'preflight.json').read_bytes()),
                   code_sha256=digest(Path(__file__).read_bytes()), core_sha256=digest(Path(M.__file__).read_bytes()),
                   commit=os.environ.get('GITHUB_SHA', 'local'),
                   versions=dict(numpy=np.__version__, pandas=pd.__version__, scipy=scipy.__version__),
                   estimand='fixed-observation-design weighted MI minus fixed-margin independence-null mean',
                   interpretation='Association differences; does not establish lag, genetic sorting, or absence of plasticity', **result)
    write_json(args.output/'receipt.json', receipt)
    print(json.dumps(verify(args.output)), flush=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--self-test', action='store_true')
    parser.add_argument('--verify', type=Path)
    for name in ('original', 'measurements', 'authority', 'reference', 'output'):
        parser.add_argument('--'+name, type=Path)
    parser.add_argument('--support-only', action='store_true')
    args = parser.parse_args()
    if args.self_test:
        print(json.dumps(self_test()))
    elif args.verify:
        print(json.dumps(verify(args.verify)))
    else:
        if not all(getattr(args, n) is not None for n in ('original', 'measurements', 'authority', 'reference', 'output')):
            parser.error('Source, authority, reference and output paths are required')
        main(args)
