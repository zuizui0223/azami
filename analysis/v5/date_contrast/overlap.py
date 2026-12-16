"""Descriptive geographic contrast restricted to shared introduced climates."""
import numpy as np
from scipy.spatial import cKDTree
from ..date_chroma.analyze import AX


def _weights(a, b, ca, cb, width):
    """All cross-region edges, weighted by the inverse larger endpoint degree.

    Return the weight and weighted raw north-minus-other chroma difference
    incident on each endpoint. Never construct the full pairwise matrix.
    """
    na, nb = len(a), len(b)
    ta, tb = cKDTree(a), cKDTree(b)
    da = tb.query_ball_point(a, width, p=np.inf, return_length=True)
    db = ta.query_ball_point(b, width, p=np.inf, return_length=True)
    assert da.sum() == db.sum()
    wa, wb = np.zeros(na), np.zeros(nb)
    sa, sb = np.zeros(na), np.zeros(nb)
    # Query from the less numerous side, skipping all unsupported records.
    ids = np.flatnonzero(db)
    stop = 0
    cumulative = np.cumsum(db[ids])
    while stop < len(ids):
        start = stop
        base = cumulative[start-1] if start else 0
        stop = max(start+1, np.searchsorted(cumulative, base+250000, side='right'))
        ix = ids[start:stop]
        links = ta.query_ball_point(b[ix], width, p=np.inf, return_sorted=False)
        ia = np.concatenate(links).astype(np.intp, copy=False)
        ib = np.repeat(ix, db[ix])
        w = 1.0 / np.maximum(da[ia], db[ib])
        diff = w * (ca[ia] - cb[ib])
        wa += np.bincount(ia, w, minlength=na)
        wb += np.bincount(ib, w, minlength=nb)
        sa += np.bincount(ia, diff, minlength=na)
        sb += np.bincount(ib, diff, minlength=nb)
    for d, w in [(da, wa), (db, wb)]:
        assert np.array_equal(d > 0, w > 0)
        assert (w <= 1+1.e-9).all()
    np.testing.assert_allclose([wa.sum(), sa.sum()], [wb.sum(), sb.sum()], atol=1.e-8)
    return int(da.sum()), (wa, wb), (sa, sb)


def overlap(dest, species, cohort):
    """Compare raw C* across Northern America and the remaining introduced area.

    Distances are maxima over five destination-standardized climate axes.
    Adding an integer month coordinate forces an exact seasonal month match
    because all distance thresholds are below one. No uncertainty is inferred.
    """
    assert dest.obs_id.is_unique and dest.tdwg1.notna().all()
    north = dest.tdwg1.to_numpy() == 7
    side = [north, ~north]
    x = dest[AX].to_numpy(float)
    sd = x.std(0)
    z = (x - x.mean(0)) / np.where(sd > 0, sd, 1.)
    c = dest.chroma.to_numpy(float)
    assert np.isfinite(z).all() and np.isfinite(c).all()
    month = dest.date.dt.month.to_numpy()-1
    if 'latitude' in dest:
        south = dest.latitude.to_numpy() < 0
    else:
        angle = 2*np.pi*(dest.date.dt.dayofyear.to_numpy()-.5)/(365+dest.date.dt.is_leap_year.to_numpy(int))
        south = dest.cs.to_numpy()*np.cos(angle) + dest.sn.to_numpy()*np.sin(angle) < 0
    season = (month+6*south) % 12
    block = dest.block.to_numpy()
    rows = []
    for require_month in (False, True):
        profile = np.column_stack([z, season]) if require_month else z
        for width in (.25, .50, .75):
            edges, weights, diff = _weights(profile[north], profile[~north], c[north], c[~north], width)
            mass = weights[0].sum()
            row = dict(species=species, cohort=cohort, width=width, same_month=require_month,
                       edges=edges, mass=mass, descriptive_only=True)
            adequate = True
            deletion = []
            disjoint = not np.intersect1d(block[north], block[~north]).size
            for name, idx, w, v in zip(('na','other'), side, weights, diff):
                inv = np.unique(block[idx], return_inverse=True)[1].reshape(-1)
                bw = np.bincount(inv, weights=w)
                n, k = np.count_nonzero(w), np.count_nonzero(bw)
                adequate &= n >= 40 and k >= 5
                row.update({name+'_total': len(w), name+'_n': n, name+'_blocks': k,
                            name+'_effective_blocks': mass**2/(bw@bw) if mass else 0.,
                            name+'_max_share': bw.max()/mass if mass else np.nan})
                if k > 1:
                    active = bw > 0
                    bd = np.bincount(inv, weights=v)
                    deletion.extend((v.sum()-bd[active])/(mass-bw[active]))
            row.update(adequate=adequate, max_abs_smd=np.nan, C_diff=np.nan,
                       fixed_delete_min=np.nan, fixed_delete_max=np.nan)
            if mass:
                ax, bx = [np.average(z[idx], axis=0, weights=w) for idx,w in zip(side, weights)]
                row['max_abs_smd'] = np.max(np.abs(ax-bx))
                assert row['max_abs_smd'] <= width+1.e-9
            if adequate:
                means = [np.average(c[idx], weights=w) for idx,w in zip(side, weights)]
                row['C_diff'] = means[0]-means[1]
                np.testing.assert_allclose(row['C_diff'], diff[0].sum()/mass, atol=1.e-8)
                if disjoint:
                    row.update(fixed_delete_min=min(deletion), fixed_delete_max=max(deletion))
            rows.append(row)
    return rows
