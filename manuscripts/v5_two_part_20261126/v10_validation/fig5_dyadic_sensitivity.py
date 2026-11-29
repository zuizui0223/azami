"""Figure 5a sensitivity: remove one 20-degree endpoint block, refit all six terms.

Matching, native scaling and record weights are fixed to the frozen fit. Deleting a
block removes every pair touching it on either side, including self-loops. Refit
every deletion and construct the equal-block delete-one jackknife covariance.
Overlapping pair deletions, unequal block sizes and limited geographic replication
make this an influence/sensitivity analysis; the t approximation is descriptive.
The six terms for both species use one Holm family. Export only aggregate results.
"""
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import t

TRAITS = ("chroma", "angle", "outline")
TARGETS = {
    "Cirsium arvense": (457, [0.2051214014068972, 0.1123795699542117, 0.0287413229175512,
                             -0.0552541044217485, -0.132946559146235, -0.0339462890214393]),
    "Cirsium vulgare": (338, [0.0293671666363607, 0.0816552885776679, 0.1030961686848679,
                             0.1416589890296686, 0.0090775269813487, -0.0323868259147274]),
}


def subset_pairs(data, keep):
    """Drop complete pairs and renumber the pair ID for the original profiled fit."""
    source_pair = np.asarray(data["p"])
    take = keep[source_pair]
    remap = np.cumsum(keep, dtype=int) - 1
    out = {name: data[name][take] for name in ("f", "y", "w")}
    out["p"] = remap[source_pair[take]]
    out["blocks"] = data["blocks"][keep]
    return out


def replicate_covariance(replicates):
    """The jackknife sum of outer products is positive semidefinite by construction."""
    centered = replicates - replicates.mean(axis=0)
    n = len(centered)
    return (n - 1) / n * (centered.T @ centered)


def analyse_species(sp, d, native_blocks, introduced_blocks, curve_info=None):
    from analysis.v5.phenotype_continuous_enrichment import fit_raw
    from analysis.v5.part2_matched_continuous import dyadic_cov
    gn = np.asarray(native_blocks)
    gi = np.asarray(introduced_blocks)
    expected_n, expected_beta = TARGETS[sp]
    assert gn.shape == gi.shape == (expected_n,)
    np.testing.assert_array_equal(gn, d["blocks"])
    active = np.arange(6)
    beta, score, hessian = fit_raw(d, active)
    np.testing.assert_allclose(beta, expected_beta, rtol=0, atol=2e-7)
    old_cov, df = dyadic_cov(score, hessian, gn, gi)
    blocks = np.unique(np.r_[gn,gi])
    assert df == min(len(np.unique(gn)),len(np.unique(gi))) - 1
    estimates = []
    omitted_pairs = []
    failures = 0
    for block in blocks:
        keep = (gn != block) & (gi != block)
        omitted_pairs.append(int((~keep).sum()))
        try:
            fit, _, _ = fit_raw(subset_pairs(d, keep), active)
            if not np.isfinite(fit).all():
                raise ValueError("nonfinite replicate")
            estimates.append(fit)
        except (ValueError, AssertionError, np.linalg.LinAlgError, FloatingPointError):
            failures += 1
    rows = []
    valid = not failures
    if valid:
        estimates = np.stack(estimates)
        cov = replicate_covariance(estimates)
        if np.linalg.eigvalsh(cov).min() < -1e-10:
            raise ValueError("negative jackknife eigenvalue")
        if curve_info is not None:
            center, scale, quantiles, curve_rows, contrast_rows = curve_info
            grids, fixed = chroma_results(sp, beta, old_cov, cov, df, center, scale, quantiles)
            curve_rows.extend(grids)
            contrast_rows.extend(fixed)
    for j in range(6):
        idx = [j % 3, j % 3 + 3]
        row = dict(species=sp, pairs=expected_n, native_regions=len(np.unique(gn)),
                   introduced_regions=len(np.unique(gi)), distinct_endpoint_blocks=len(blocks),
                   failed_deletions=failures, min_pairs_removed=min(omitted_pairs),
                   max_pairs_removed=max(omitted_pairs), trait=TRAITS[j % 3],
                   term="linear" if j < 3 else "quadratic", beta=float(beta[j]), df=df,
                   original_trait_block_min_eigen=float(np.linalg.eigvalsh(old_cov[np.ix_(idx,idx)]).min()),
                   original_full_min_eigen=float(np.linalg.eigvalsh(old_cov).min()),
                   status="incomplete_delete_one_fits" if not valid else "estimated")
        if valid:
            se = float(np.sqrt(cov[j,j]))
            row.update(min_delete_beta=float(estimates[:,j].min()),
                       max_delete_beta=float(estimates[:,j].max()),
                       jackknife_trait_min_eigen=float(np.linalg.eigvalsh(cov[np.ix_(idx,idx)]).min()),
                       jackknife_full_min_eigen=float(np.linalg.eigvalsh(cov).min()),
                       deletes_positive=int((estimates[:,j] > 0).sum()),
                       deletes_negative=int((estimates[:,j] < 0).sum()))
            if se > 0:
                width = t.ppf(.975, df) * se
                row.update(jackknife_se=se,pointwise_low=beta[j]-width,pointwise_high=beta[j]+width,
                           p=2*t.sf(abs(beta[j]/se),df))
            else:
                row["status"]="zero_jackknife_variance"
        rows.append(row)
    return rows


def chroma_results(sp, beta, old_cov, cov, df, center, scale, quantiles):
    """Pointwise, fixed-design Wald intervals versus P50 or another percentile."""
    def features(x):
        z = (x-center)/scale
        return np.array([z,z*z])
    ix = [0,3]
    b = beta[ix]
    crit = t.ppf(.975,df)
    def contrast(x1,x0):
        f = features(x1)-features(x0)
        logratio = float(f@b)
        row = dict(species=sp,trait="chroma",ratio=float(np.exp(logratio)),df=df)
        for label,vcov in (("original",old_cov),("jackknife",cov)):
            var = float(f@vcov[np.ix_(ix,ix)]@f)
            if label=="jackknife" and var < -1e-12:
                raise ValueError("Non-PSD contrast in jackknife covariance")
            row[label+"_log_variance"] = var
            width = crit*np.sqrt(max(var,0.)) if var>=-1e-15 else np.nan
            row[label+"_lower"] = np.exp(logratio-width)
            row[label+"_upper"] = np.exp(logratio+width)
        return row
    percentiles = [5,10,30,50,70,90,95]
    q = dict(zip(percentiles,quantiles,strict=True))
    np.testing.assert_allclose(center,q[50],atol=1e-12,rtol=0)
    grid = [dict(value=x,native_z=(x-center)/scale,**contrast(x,center))
            for x in np.linspace(q[5],q[95],101)]
    specified = [(5,50),(10,50),(30,50),(50,50),(70,50),(90,50),(95,50),(95,90),(90,10)]
    fixed = [dict(numerator_percentile=num,denominator_percentile=den,numerator_chroma=q[num],
                  denominator_chroma=q[den],**contrast(q[num],q[den])) for num,den in specified]
    return grid,fixed


def analyse_frame(sp, frame, *, curve_rows=None, contrast_rows=None):
    from analysis.v5.part2_matched_continuous import (
        AXES, NAMES, RANGES, cell_data, match_one, native_reference, raw_pairs,
    )
    assert tuple(NAMES) == TRAITS
    (a, va, ia), (b, vb, ib) = [
        cell_data(frame.loc[frame.range_state == r], 1) for r in RANGES
    ]
    ca, cb = a[list(AXES)].to_numpy(), b[list(AXES)].to_numpy()
    mean, sd = ca.mean(0), ca.std(0)
    left, right = match_one((ca - mean)/sd, (cb - mean)/sd, tuple(range(5)))
    gn, gi = a.block.to_numpy()[left], b.block.to_numpy()[right]
    a_counts = a["count"].to_numpy()
    center, scale, qq = native_reference(va, ia, 1/a_counts[ia], len(a))
    values = np.vstack([va,vb])
    d = raw_pairs(values, np.r_[ia,ib+len(a)], np.ones(len(values), bool),
                  left, right+len(a), np.r_[a_counts,b["count"].to_numpy()], center,scale,gn)
    if (curve_rows is None) != (contrast_rows is None):
        raise ValueError("Provide both curve and contrast output lists or neither")
    extras = None if curve_rows is None else (center[0],scale[0],qq[0],curve_rows,contrast_rows)
    return analyse_species(sp, d, gn, gi, extras)


def write_results(rows, output_dir):
    from statsmodels.stats.multitest import multipletests
    result = pd.DataFrame(rows)
    expected = {(sp,trait,term) for sp in TARGETS for trait in TRAITS for term in ("linear","quadratic")}
    assert len(result) == 12 and set(result[["species","trait","term"]].itertuples(index=False,name=None)) == expected
    if "p" not in result: result["p"] = np.nan
    result["holm12"] = multipletests(result.p.fillna(1),method="holm")[1]
    result.loc[result.status != "estimated","holm12"] = np.nan
    output_dir = Path(output_dir)
    output_dir.mkdir(parents=True,exist_ok=True)
    result.to_csv(output_dir/"fig5a_block_jackknife.csv",index=False)
    return result


def self_test():
    # Pairs touch shared blocks on opposite sides; self-loop pairs are removed once.
    a = np.array([0,1,2,3,4]); b = np.array([1,1,3,4,5])
    p = np.array([0,1,2,3,4,0,1,2,3,4])
    d = dict(f=np.arange(20).reshape(10,2),y=np.repeat([0.,1.],5),w=np.ones(10),p=p,blocks=a)
    sub = subset_pairs(d,(a!=1)&(b!=1))
    np.testing.assert_array_equal(sub["p"],[0,1,2,0,1,2])
    np.testing.assert_array_equal(sub["f"][:,0],[4,6,8,14,16,18])
    # Check the known jackknife variance of an ordinary iid sample mean.
    x=np.array([1.,2.,5.,9.]); replicates=np.stack([np.delete(x,i).mean() for i in range(len(x))])[:,None]
    np.testing.assert_allclose(replicate_covariance(replicates)[0,0],x.var(ddof=1)/len(x))
    print("Complete-pair deletion and jackknife scaling verified",flush=True)


if __name__ == "__main__":
    import argparse
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--self-test",action="store_true",required=True)
    parser.parse_args()
    self_test()
