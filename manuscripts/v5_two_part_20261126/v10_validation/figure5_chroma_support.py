"""Read the archived C. vulgare fitted data; quantify shape on fixed native quantiles.

This script requires the original journal-figure ZIP. The conditional model is
log R(x) = b*z + c*z**2, with unit ratio at z=0. Both archived fitters used t
intervals on this log scale for displayed curves. Reconstruct only the
two-coefficient covariance block needed for chroma. Check that every result
agrees with BOTH the archived 101-point intervals and, where supplied, the
archived exact-percentile intervals. Generated contrasts are descriptive,
per-contrast Wald intervals, not simultaneous bands or region sign-flip tests.
The analysis conditions on the existing photographic measurements.
"""
import argparse
import hashlib
import json
from pathlib import Path
from zipfile import ZipFile
import numpy as np
import pandas as pd
from scipy.stats import t

SPECIES = 'Cirsium vulgare'
MODELS = ('matched_range', 'native_core95', 'density_surplus')
PREFIX = 'azami_journal_figures/'
PROJECT_SHA = 'd847e8d595e850ef15bae6afc39ea2fe0a88a3c94f844b6464a40f594ff6e3c5'


def read_table(z, manifest, name):
    part = 'data/' + name
    raw = z.read(PREFIX + part)
    assert hashlib.sha256(raw).hexdigest() == manifest[part], name
    with z.open(PREFIX + part) as src:
        df = pd.read_csv(src)
    return df.loc[df['species'].eq(SPECIES) & df['trait'].eq('chroma')].copy()


def features(x, center, scale):
    z = (np.asarray(x) - center) / scale
    return np.column_stack([z, z**2])


def curve_rows(x, beta, cov, crit):
    logratio = x @ beta
    var = np.einsum('ij,jk,ik->i', x, cov, x)
    assert var.min() >= -1e-12
    delta = crit * np.sqrt(np.maximum(var, 0))
    return np.exp(np.column_stack([logratio, logratio-delta, logratio+delta]))


def diagnostic(inputs, model, fixed_x, probs):
    if model == 'matched_range':
        co = inputs['matched_range/coefficients.csv'].set_index('term')
        points = inputs['matched_range/curves.csv']
        coef, point_col, low_col, high_col = 'beta', 'relative_density', 'lower', 'upper'
        df = int(co.loc['linear','df'])
    else:
        co = inputs['novel_climate/continuous_coefficients.csv'].query('definition==@model').set_index('term')
        co = co.rename(index={'directional':'linear'})
        points = inputs['novel_climate/curves.csv'].query('definition==@model')
        coef, point_col, low_col, high_col = 'coefficient', 'relative_enrichment', 'lo','hi'
        df = int(co.loc['linear','regions'] - 1)
    center = co.loc['linear', 'native_center']
    scale = co.loc['linear', 'native_sd']
    beta = co.loc[['linear','quadratic'], coef].values
    se1, se2 = co.loc[['linear','quadratic'], 'se'].values
    crit = t.ppf(.975, df)
    z = points['native_z'].values
    var = (np.log(points[high_col]/points[low_col]) / (2*crit))**2
    design = 2 * z**3
    cross_covariance = (design @ (var - z**2 * se1**2 - z**4 * se2**2)) / (design @ design)
    cov = np.array([[se1**2, cross_covariance],[cross_covariance,se2**2]])
    eig_min, eig_max = np.linalg.eigvalsh(cov)
    independently_recovered, *_ = np.linalg.lstsq(np.column_stack([z**2, 2*z**3, z**4]),var,rcond=None)
    np.testing.assert_allclose(independently_recovered,[se1**2,cross_covariance,se2**2],atol=1e-12,rtol=0)
    diag = dict(model=model,df=df,var_linear=se1**2,var_quadratic=se2**2,cov_linear_quadratic=cross_covariance,
                implied_correlation=cross_covariance/(se1*se2),smallest_eigenvalue=eig_min,
                largest_eigenvalue=eig_max,minimum_displayed_log_ratio_variance=float(var.min()),
                maximum_displayed_log_ratio_variance=float(var.max()))
    modeled = curve_rows(features(points.value, center, scale), beta, cov, crit)
    archived = points[[point_col, low_col, high_col]].values
    error = float(np.abs(modeled-archived).max())
    assert error < 5e-12
    design = features(fixed_x, center, scale)
    ratios = curve_rows(design, beta, cov, crit)
    output = []
    for i, p in enumerate(probs):
        output.append(dict(model=model,native_percentile=p,photographic_chroma=fixed_x[i],
                           ratio=ratios[i,0],pointwise_low=ratios[i,1],pointwise_high=ratios[i,2],
                           fixed_margin_worst_corr_low=np.exp(design[i] @ beta-crit*(abs(design[i]) @ [se1,se2])),
                           fixed_margin_worst_corr_high=np.exp(design[i] @ beta+crit*(abs(design[i]) @ [se1,se2]))))
    if model != 'matched_range':
        source = inputs['novel_climate/quantile_comparison.csv'].query('definition==@model')
        for _,row in source.iterrows():
            i=probs.index(int(round(100*row.native_percentile)))
            np.testing.assert_allclose(row[['relative_enrichment','lo','hi']].astype(float), ratios[i],
                                       atol=5e-12, rtol=0)
    contrasts = []
    for p2,p1 in [(90,10),(95,90)]:
        i2,i1 = probs.index(p2), probs.index(p1)
        diff=design[i2]-design[i1]
        variance=float(diff @ cov @ diff)
        ratio=np.exp(diff @ beta)
        lo,hi=(ratio*np.exp(-crit*np.sqrt(variance)),ratio*np.exp(crit*np.sqrt(variance))) if variance>=0 else (np.nan,np.nan)
        contrasts.append(dict(model=model,numerator_native_percentile=p2,denominator_native_percentile=p1,
                              numerator_chroma=fixed_x[i2],denominator_chroma=fixed_x[i1],
                              relative_ratio=ratio,log_contrast_variance=variance,pointwise_low=lo,pointwise_high=hi,t_df=df,
                              status='finite_archived_covariance_contrast' if variance>=0 else 'negative_variance_interval_undefined'))
    return output, contrasts, diag, error


def main():
    p = argparse.ArgumentParser()
    p.add_argument('journal_zip', type=Path); p.add_argument('output_directory', type=Path)
    args = p.parse_args()
    assert hashlib.sha256(args.journal_zip.read_bytes()).hexdigest() == PROJECT_SHA
    names = ['matched_range/coefficients.csv', 'matched_range/curves.csv',
             'novel_climate/continuous_coefficients.csv', 'novel_climate/curves.csv',
             'novel_climate/quantile_comparison.csv']
    with ZipFile(args.journal_zip) as z:
        manifest = json.loads(z.read(PREFIX + 'MANIFEST_SHA256.json'))
        inputs = {name: read_table(z, manifest, name) for name in names}
    quant = inputs['novel_climate/quantile_comparison.csv'].query('definition=="native_core95"').sort_values('native_percentile')
    grid = inputs['novel_climate/curves.csv'].query('definition=="native_core95"').sort_values('value')
    probs = [5] + (quant.native_percentile * 100).round().astype(int).tolist() + [95]
    assert probs == [5,10,30,50,70,90,95]
    fixed_x = np.array([grid.value.iloc[0], *quant.value.tolist(), grid.value.iloc[-1]])
    point_rows, pair_rows, diagnostics = [],[],[]
    for model in MODELS:
        points, pairs, diag, err = diagnostic(inputs,model,fixed_x,probs)
        point_rows.extend(points); pair_rows.extend(pairs); diagnostics.append(diag); print(f'{model}: max archived-interval error {err:.3g}')
    out = args.output_directory; out.mkdir(parents=True,exist_ok=True)
    pd.DataFrame(point_rows).to_csv(out/'chroma_native_quantiles.csv',index=False)
    pd.DataFrame(diagnostics).to_csv(out/'chroma_covariance_audit.csv',index=False)
    pd.DataFrame(pair_rows).to_csv(out/'chroma_shape_contrasts.csv',index=False)

if __name__ == '__main__':
    main()
