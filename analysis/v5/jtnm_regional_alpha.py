"""Pure, aggregate-only three-arm equal-record-depth alpha calculations.

Geography and HDR adjoint retain PR282 algorithms at commit
88af3b0e5cd16a8a0528c35d29cc5bd9bf322e2f (occupied_components,
summarize_partition, membership). Exact finite-roster entropy follows PR328
4c482f14d981a65e1ac21b5ccd2c8f620924fbbc. No data loading or raw export.
"""
from itertools import combinations, product

import numpy as np
from scipy.ndimage import gaussian_filter
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components
from scipy.spatial import cKDTree
from scipy.stats import hypergeom

DEPTH = 20
DEPTH_SUPPORT = (20, 50, 100)
MIN_OBSERVERS = 10
CALIPER = .10
MIN_CONTROLS = 3
TOL = 1e-8
STEP, BANDWIDTH, EARTH = .25, .5, 6371.0088
ARMS = ('I', 'H', 'R')


def close(a, b):
    np.testing.assert_allclose(a, b, rtol=0, atol=TOL)


def expected_entropy(counts, depth=DEPTH):
    """E[plug-in entropy of depth distinct records], NOT population entropy."""
    c = np.asarray(counts)
    if c.ndim != 1 or not np.isfinite(c).all() or (c < 0).any() or (c != c.astype(np.int64)).any():
        raise ValueError('invalid integer state counts')
    c = c.astype(np.int64)
    if not isinstance(depth, (int, np.integer)) or depth < 1 or c.sum() < depth:
        raise ValueError('unsupported depth')
    k = np.arange(1, depth + 1)
    p = k / depth
    h = float(np.sum(hypergeom.pmf(k[None, :], int(c.sum()), c[:, None], depth) * (-p * np.log(p))[None, :]))
    if not np.isfinite(h) or not -TOL <= h <= np.log(depth) + TOL:
        raise ValueError('entropy expectation outside bounds')
    return h


def count_profile(code, state, observer, cells):
    """Record weights; retain integer cell-by-state counts only in memory."""
    c, s, u = np.asarray(code), np.asarray(state), np.asarray(observer)
    if c.ndim != 1 or s.shape != c.shape or u.shape != c.shape or not len(c):
        raise ValueError('empty or incompatible profile arrays')
    if not isinstance(cells, int) or cells < 1:
        raise ValueError('invalid cell count')
    if not np.isfinite(c).all() or not np.isfinite(s).all():
        raise ValueError('nonfinite cell or state')
    if (c != c.astype(int)).any() or (s != s.astype(int)).any() or (c < 0).any() or (c >= cells).any() or (s < 0).any() or (s >= 27).any():
        raise ValueError('cell or state outside frozen roster')
    c, s = c.astype(int), s.astype(int)
    counts = np.bincount(c * 27 + s, minlength=cells * 27).reshape(cells, 27)
    n = counts.sum(1)
    pairs = np.unique(np.column_stack((c.astype(str), u.astype(str))), axis=0)
    o = np.bincount(pairs[:, 0].astype(int), minlength=cells)
    if (o > n).any() or int(n.sum()) != len(c):
        raise ValueError('profile accounting failure')
    return dict(counts=counts, n=n, o=o, p=n / len(c), total=len(c), observers=len(np.unique(u)))


def triplet_alpha(profiles, severity_i, severity_h):
    """Same cells, weights and depth for I, H and R; unsupported != error."""
    if set(profiles) != set(ARMS):
        raise ValueError('exactly I, H and R are required')
    if not np.isfinite([severity_i, severity_h]).all() or not all(-TOL <= x <= 1 + TOL for x in (severity_i, severity_h)):
        raise ValueError('invalid climate severity')
    pp = [profiles[a] for a in ARMS]
    k = len(pp[0]['n'])
    for p in pp:
        if p['counts'].shape != (k, 27) or (p['counts'] < 0).any():
            raise ValueError('invalid profile shape or counts')
        np.testing.assert_array_equal(p['counts'].sum(1), p['n'])
        close(p['p'], p['n'] / p['total'])
    base = np.minimum.reduce([p['p'] for p in pp])
    observer_gate = np.logical_and.reduce([p['o'] >= MIN_OBSERVERS for p in pp])
    row = dict(severity_I=float(severity_i), severity_H=float(severity_h),
               severity_gap=float(abs(severity_i - severity_h)),
               severity_match=bool(abs(severity_i - severity_h) <= CALIPER + 1e-12),
               depth=DEPTH, climate_cells=k)
    for a, p in zip(ARMS, pp):
        row[a + '_records'] = int(p['total'])
        row[a + '_observers'] = int(p['observers'])
        row[a + '_eligible_cells'] = int(((p['n'] >= DEPTH) & (p['o'] >= MIN_OBSERVERS)).sum())
    for d in DEPTH_SUPPORT:
        keep = observer_gate & np.logical_and.reduce([p['n'] >= d for p in pp])
        row['depth' + str(d) + '_cells'] = int(keep.sum())
        row['depth' + str(d) + '_common_mass'] = float(base[keep].sum())
    keep = observer_gate & np.logical_and.reduce([p['n'] >= DEPTH for p in pp])
    mass = float(base[keep].sum())
    row['common_mass'] = mass
    row['common_support'] = bool(mass > 0)
    for a, p in zip(ARMS, pp):
        row[a + '_retained_mass'] = float(p['p'][keep].sum())
    row['status'] = ('descriptive' if row['severity_match'] and mass > 0 else
                     'severity_mismatch' if not row['severity_match'] else 'no_three_way_depth_support')
    values = None
    if row['status'] == 'descriptive':
        w = base[keep] / mass
        ha = {a: float(w @ np.array([expected_entropy(c) for c in p['counts'][keep]])) for a, p in zip(ARMS, pp)}
        di, dh = ha['I'] - ha['R'], ha['H'] - ha['R']
        delta = ha['I'] - ha['H']
        close(di - dh, delta)
        values = dict(H_alpha_I=ha['I'], H_alpha_H=ha['H'], H_alpha_R=ha['R'],
                      I_minus_R=di, H_minus_R=dh, I_minus_H=delta,
                      D1_alpha_I=float(np.exp(ha['I'])), D1_alpha_H=float(np.exp(ha['H'])),
                      D1_alpha_R=float(np.exp(ha['R'])),
                      I_vs_H_percent=float(100 * np.expm1(delta)))
    return row, values


def occupied_components(lat, lon, distance=500):
    """Exact original 0.5-degree occupied-cell graph, spherical distance."""
    lat, lon = np.asarray(lat, float), np.asarray(lon, float)
    if lat.shape != lon.shape or lat.ndim != 1 or not len(lat) or not np.isfinite(lat).all() or not np.isfinite(lon).all():
        raise ValueError('invalid geographic arrays')
    if (abs(lat) > 90).any() or (abs(lon) > 180).any() or not 0 < distance < np.pi * EARTH:
        raise ValueError('invalid geographic range')
    row = np.minimum(np.floor((lat + 90) * 2).astype(int), 359)
    col = np.floor(((lon + 180) % 360) * 2).astype(int)
    cells, inv = np.unique(np.column_stack((row, col)), axis=0, return_inverse=True)
    y = np.deg2rad((cells[:, 0] + .5) / 2 - 90)
    x = np.deg2rad((cells[:, 1] + .5) / 2 - 180)
    xyz = np.column_stack((np.cos(y) * np.cos(x), np.cos(y) * np.sin(x), np.sin(y)))
    pairs = cKDTree(xyz).query_pairs(2 * np.sin(distance / (2 * EARTH)), output_type='ndarray')
    graph = coo_matrix((np.ones(len(pairs), dtype=np.int8), (pairs[:, 0], pairs[:, 1])), shape=(len(cells), len(cells))).tocsr()
    k, lab = connected_components(graph, directed=False)
    size = np.bincount(lab[inv], minlength=k)
    order = np.lexsort((np.arange(k), -size))
    ids = np.empty(k, int)
    ids[order] = np.arange(k)
    return ids[lab[inv]], inv


def partition(species, range_state, indices, frame, observer):
    """Same original component >=100 records / >=20 observers gate."""
    ix = np.asarray(indices, int)
    labels, cells = occupied_components(frame.latitude.to_numpy(float)[ix], frame.longitude.to_numpy(float)[ix])
    groups, rows, sparse_records = {}, [], 0
    for label in np.unique(labels):
        local = np.flatnonzero(labels == label)
        g = ix[local]
        o = len(np.unique(observer[g]))
        if len(g) < 100 or o < 20:
            sparse_records += len(g)
            continue
        gid = ('N' if range_state == 'native' else 'I') + f'{int(label) + 1:03d}'
        groups[gid] = g
        rows.append(dict(species=species, distance_km=500, range_state=range_state, component=gid,
                         records=len(g), observers=o, occupied_cells=len(np.unique(cells[local]))))
    represented = sum(len(g) for g in groups.values())
    if represented + sparse_records != len(ix):
        raise ValueError('geographic component accounting failure')
    coverage = dict(species=species, distance_km=500, range_state=range_state, records=len(ix),
                    all_components=len(np.unique(labels)), supported_components=len(groups),
                    supported_records=represented, sparse_components=len(np.unique(labels)) - len(groups), sparse_records=sparse_records)
    return groups, rows, coverage


def membership(z, lo, mask):
    """Exact original adjoint of trilinear deposition + truncated Gaussian."""
    z = np.asarray(z, float)
    if z.ndim != 2 or z.shape[1] != 3 or not np.isfinite(z).all():
        raise ValueError('invalid HDR query')
    pad = int(np.ceil(4 * BANDWIDTH / STEP)) + 1
    field = gaussian_filter(np.pad(mask.astype(float), pad), BANDWIDTH / STEP, mode='constant', truncate=4.)
    a = z / STEP
    b = np.floor(a).astype(np.int64)
    f, base = a - b, b - (lo - pad)
    ans = np.zeros(len(z))
    for offset in product((0, 1), repeat=3):
        o = np.asarray(offset)
        i = base + o
        valid = np.all((i >= 0) & (i < np.asarray(field.shape)), axis=1)
        coeff = np.prod(np.where(o, f, 1 - f), axis=1)
        ans[valid] += coeff[valid] * field[tuple(i[valid].T)]
    if not ((ans >= -TOL) & (ans <= 1 + TOL)).all():
        raise ValueError('invalid HDR membership')
    return np.clip(ans, 0., 1.)


def self_test():
    # Exhaustive finite-roster enumeration independently verifies the expectation.
    labels = np.repeat(np.arange(3), [3, 2, 2])
    def entropy(v):
        p = np.bincount(v, minlength=3) / len(v)
        return -float(np.sum(p[p > 0] * np.log(p[p > 0])))
    exact = np.mean([entropy(labels[list(ix)]) for ix in combinations(range(7), 3)])
    close(expected_entropy([3, 2, 2], 3), exact)
    close(expected_entropy([20, 0, 0]), 0)
    close(expected_entropy(np.ones(20, int)), np.log(20))
    def prof(codes, states, users=None):
        return count_profile(np.array(codes), np.array(states), np.arange(len(codes)) if users is None else np.array(users), 2)
    p = prof([0] * 20 + [1] * 20, list(range(20)) + [0] * 20)
    q = prof([0] * 40 + [1] * 20, list(range(20)) * 2 + [0] * 20)
    row, v = triplet_alpha(dict(I=p, H=p, R=q), .3, .3)
    close(v['I_minus_H'], 0)
    # Independent reference trait changes cancel when its occupancy is held fixed.
    r1 = prof([0] * 20 + [1] * 20, [0] * 40)
    r2 = prof([0] * 20 + [1] * 20, list(range(20)) * 2)
    a = triplet_alpha(dict(I=p, H=r1, R=r1), .4, .4)[1]
    b = triplet_alpha(dict(I=p, H=r1, R=r2), .4, .4)[1]
    close(a['I_minus_H'], b['I_minus_H'])
    close(a['I_minus_H'], np.log(20) / 2)
    # A cell with many records but only nine observers remains ineligible.
    poor = prof([0] * 20 + [1] * 20, [0] * 40, list(np.arange(20) % 9) + list(range(20, 40)))
    row, v = triplet_alpha(dict(I=p, H=p, R=poor), .4, .4)
    assert row['depth20_cells'] == 1 and row['depth50_cells'] == row['depth100_cells'] == 0
    close(v['H_alpha_I'], 0)
    left, right = prof([0] * 20, [0] * 20), prof([1] * 20, [0] * 20)
    row, v = triplet_alpha(dict(I=left, H=right, R=p), .4, .4)
    assert row['status'] == 'no_three_way_depth_support' and v is None
    row, v = triplet_alpha(dict(I=p, H=p, R=p), .2, .3001)
    assert row['status'] == 'severity_mismatch' and row['common_support'] and v is None
    assert triplet_alpha(dict(I=p, H=p, R=p), .2, .3)[0]['severity_match']
    for bad in ([1.5, 20], [-1, 30], [np.nan, 30]):
        try:
            expected_entropy(bad)
        except ValueError:
            pass
        else:
            raise AssertionError('invalid counts accepted')
    lab, _ = occupied_components(np.array([0., 0., 0., 0., 40., 40.]), np.array([179.8, -179.8, 178., 175., -100., -100.]))
    assert len(np.unique(lab)) == 2 and len(np.unique(lab[:4])) == 1 and lab[4] == lab[5] != lab[0]
    print('PASS exact alpha enumeration, shared-reference cancellation, support/severity gates, malformed-count rejection, antimeridian graph')


if __name__ == '__main__':
    self_test()
