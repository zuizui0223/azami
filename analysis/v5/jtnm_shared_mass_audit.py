"""Exact shared/excess climate probability mass accounting from verified density-band aggregates."""
import argparse
import hashlib
import json
import zipfile
from pathlib import Path

import numpy as np
import pandas as pd

SHA = '0abee432de5b27bd1a1c5094d6c8b530a6e7ef53ba54dbcce2db82a547debbbb'
KEY = ['species', 'comparison', 'scale', 'region', 'continent', 'background', 'weight', 'adjustment']
TOL = 1e-9


def audit(source, output):
    assert hashlib.sha256(source.read_bytes()).hexdigest() == SHA
    with zipfile.ZipFile(source) as z:
        assert z.testzip() is None
        b = pd.read_csv(z.open('bands.csv'))
        receipt = json.load(z.open('receipt.json'))
    assert receipt['cohort'] == 161089 and len(b) == 288
    assert not b.duplicated(KEY + ['zone', 'level']).any()
    errors = {}

    def check(name, x, y):
        err = float(np.max(np.abs(np.asarray(x) - np.asarray(y))))
        errors[name] = max(err, errors.get(name, 0.))
        assert err < TOL, (name, err)

    m = b.common_climate_mass
    for arm in ('reference', 'target'):
        b[arm + '_shared_joint'] = m * b['common_' + arm + '_frequency']
        b[arm + '_excess_joint'] = b[arm + '_joint_mass'] - b[arm + '_shared_joint']
        assert b[arm + '_excess_joint'].min() >= -TOL
        assert (b[arm + '_excess_joint'] <= b[arm + '_zone_mass'] - m + TOL).all()
    b['shared_delta'] = b.target_shared_joint - b.reference_shared_joint
    b['excess_delta'] = b.target_excess_joint - b.reference_excess_joint
    check('shared_delta', b.shared_delta, m * b.common_frequency_delta)
    check('joint_delta', b.joint_mass_delta, b.shared_delta + b.excess_delta)
    for _, g in b.groupby(KEY + ['zone'], sort=True):
        assert len(g) == 3
        for arm in ('reference', 'target'):
            check(arm + '_shared_mass', g[arm + '_shared_joint'].sum(), g.common_climate_mass.iloc[0])
            check(arm + '_excess_mass', g[arm + '_excess_joint'].sum(), g[arm + '_zone_mass'].iloc[0] - g.common_climate_mass.iloc[0])
    rows = []
    for key, g in b.groupby(KEY + ['level'], sort=True):
        assert len(g) == 3
        row = dict(zip(KEY + ['level'], key))
        row.update({k: float(g[k].sum()) for k in ['joint_mass_delta', 'shared_delta', 'excess_delta', 'common_climate_mass']})
        row['inner_shared_delta'] = float(g.loc[g.zone != 'outside95', 'shared_delta'].sum())
        row['outer_shared_delta'] = float(g.loc[g.zone == 'outside95', 'shared_delta'].sum())
        den = row['joint_mass_delta']
        row['shared_fraction_of_net'] = row['shared_delta'] / den if abs(den) > TOL else np.nan
        row['inner_shared_fraction_of_net'] = row['inner_shared_delta'] / den if abs(den) > TOL else np.nan
        check('total', row['joint_mass_delta'], row['shared_delta'] + row['excess_delta'])
        check('shared_split', row['shared_delta'], row['inner_shared_delta'] + row['outer_shared_delta'])
        rows.append(row)
    s = pd.DataFrame(rows)
    assert len(s) == 96
    for _, g in s.groupby(KEY, sort=True):
        check('composition_conservation', g[['joint_mass_delta', 'shared_delta', 'excess_delta']].sum().to_numpy(), np.zeros(3))
    output.mkdir(parents=True, exist_ok=True)
    b.to_csv(output / 'band_mass_accounting.csv', index=False)
    s.to_csv(output / 'whole_range_mass_accounting.csv', index=False)
    (output / 'receipt.json').write_text(json.dumps(dict(status='COMPLETE_AGGREGATE_AUDIT', source_sha256=SHA, cohort=161089, band_rows=288, summary_rows=96, errors=errors, max_error=max(errors.values()), no_new_fit=True), indent=2) + '\n')
    print(json.dumps(errors, indent=2))


if __name__ == '__main__':
    p = argparse.ArgumentParser()
    p.add_argument('--source', type=Path, required=True)
    p.add_argument('--out', type=Path, required=True)
    a = p.parse_args()
    audit(a.source, a.out)
