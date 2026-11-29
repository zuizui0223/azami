"""Table-only Figure 5 sensitivity to heads dominated by the archived yellow colour family.

Requires the private, frozen matched observation frame, its original reference
scaling, and the C. vulgare head table. Only aggregate tables leave this script.
Put the frozen analysis project on PYTHONPATH to reuse its original estimator.
"""
from pathlib import Path
import argparse
import json

import numpy as np
import pandas as pd

from analysis.v5.phenotype_continuous_enrichment import features, fit_raw

TRAITS = ("chroma", "angle", "outline")
THRESHOLD = .5
GROUPS = {"5a": ("native", "introduced"), "5b": ("analogous", "novel")}
MODELS = ("all_original", "retained_original", "retained_reaggregated")


def read_head_totals(path):
    columns = ["obs_id", "colour_status", "corolla_lab_chroma", "corolla_yellow_fraction"]
    head = pd.read_csv(path, usecols=columns, dtype={"obs_id": str})
    head = head.loc[head.colour_status.eq("usable") & np.isfinite(head.corolla_lab_chroma)].copy()
    assert head.corolla_yellow_fraction.between(0, 1).all()
    head["flagged"] = head.corolla_yellow_fraction.gt(THRESHOLD)
    head["after"] = head.corolla_lab_chroma.mask(head.flagged)
    total = head.groupby("obs_id").agg(
        heads=("flagged", "size"), flagged_heads=("flagged", "sum"),
        original_median=("corolla_lab_chroma", "median"), retained_median=("after", "median"),
    )
    return total


def fit(data, chroma, reference, return_scores=False):
    traits = reference["columns"]
    value = data[[chroma, *traits[1:]]].to_numpy(float)
    z = (value - np.asarray(reference["center"])) / np.asarray(reference["scale"])
    p, pairs = pd.factorize(data.pair, sort=True)
    side = data.side.to_numpy(float)
    cell_n = data.groupby(["pair", "side"]).side.transform("size").to_numpy()
    weight = 1. / cell_n
    for group in (0, 1):
        select = side == group
        np.testing.assert_allclose(
            np.bincount(p[select], weights=weight[select], minlength=len(pairs)),
            np.ones(len(pairs)), rtol=0, atol=1e-10,
        )
    d = dict(f=features(z), p=p, y=side, w=weight, blocks=np.arange(len(pairs)))
    beta, scores, information = fit_raw(d, np.arange(6))
    if return_scores:
        return beta, scores, information, pairs
    return beta


def frozen_coefficients(panel, table_dir):
    if panel == "5a":
        src = pd.read_csv(table_dir / "matched_range" / "coefficients.csv")
        value = "beta"
    else:
        src = pd.read_csv(table_dir / "novel_climate" / "continuous_coefficients.csv")
        src = src.loc[src.definition == "native_core95"]
        value = "coefficient"
    src = src.loc[src.species == "Cirsium vulgare"].copy()
    src["term"] = src.term.replace({"directional": "linear"})
    keys = [(name, term) for term in ("linear", "quadratic") for name in TRAITS]
    return src.set_index(["trait", "term"]).loc[keys, value].to_numpy()


def support_counts(panel, g, label):
    return dict(
        panel=panel, group=g.group.iloc[0], original_chroma_stratum=label,
        original_observations=len(g), original_pairs=g.pair.nunique(),
        original_usable_heads=int(g.heads.sum()), excluded_heads=int(g.flagged_heads.sum()),
        observations_any_excluded=int(g.flagged_heads.gt(0).sum()),
        observations_lost_all_heads=int(g.retained_median.isna().sum()),
        additional_observations_lost_empty_opposite_arm=int((g.retained_median.notna() & ~g.pair_retained).sum()),
        retained_observations=int(g.final_retained.sum()), retained_pairs=g.loc[g.final_retained, "pair"].nunique(),
        changed_observation_median_on_retained=int((g.final_retained & g.changed).sum()),
        retained_usable_heads=int((g.loc[g.final_retained, "heads"]-g.loc[g.final_retained, "flagged_heads"]).sum()),
    )


def analyse(panel, group, reference, table_dir):
    assert set(group.side.unique()) == {0, 1}
    assert all(group.loc[group.side.eq(i), "group"].eq(name).all() for i, name in enumerate(GROUPS[panel]))
    assert not group.obs_id.duplicated().any()
    col = reference["columns"][0]
    np.testing.assert_allclose(group[col], group.original_median, rtol=0, atol=1e-10)
    surviving = group.loc[group.retained_median.notna()]
    complete = surviving.groupby("pair").side.nunique().eq(2)
    g = group.copy()
    g["pair_retained"] = g.pair.isin(complete.index[complete])
    g["final_retained"] = g.pair_retained & g.retained_median.notna()
    g["changed"] = g.retained_median.sub(g.original_median).abs().gt(1e-10)
    q30, q70 = np.asarray(reference["quantiles"])[0, [2, 4]]
    strata = np.searchsorted([q30, q70], g[col].to_numpy(), side="right")
    labels = np.array(["below_native_q30", "native_q30_to_below_q70", "at_or_above_native_q70"])
    g["stratum_label"] = labels[strata]
    count = []
    for _, side in g.groupby("side"):
        count.append(support_counts(panel, side, "all"))
        count.extend(support_counts(panel, stratum, label) for label, stratum in side.groupby("stratum_label"))
    retained = g.loc[g.final_retained]
    ref = frozen_coefficients(panel, table_dir)
    beta = [fit(g, col, reference), fit(retained, col, reference), fit(retained, "retained_median", reference)]
    np.testing.assert_allclose(beta[0], ref, rtol=0, atol=1e-7)
    rows = []
    for i, (t, term) in enumerate((t, term) for term in ("linear", "quadratic") for t in TRAITS):
        rows.append(dict(
            panel=panel, trait=t, term=term, frozen_original=ref[i],
            original_pairs=g.pair.nunique(), retained_pairs=retained.pair.nunique(),
            original_observations=len(g), retained_observations=len(retained),
            **{model: b[i] for model, b in zip(MODELS, beta)},
            change_from_support=beta[1][i]-beta[0][i],
            change_from_head_reaggregation=beta[2][i]-beta[1][i],
            total_change=beta[2][i]-beta[0][i],
        ))
    return rows, count


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--private-dir", type=Path, default=Path("frame_private"))
    parser.add_argument("--table-dir", type=Path, default=Path("evidence/azami_journal_figures/data"))
    parser.add_argument("--out", type=Path, default=Path("verification10"))
    args = parser.parse_args()
    centers = json.loads((args.private_dir / "centers.json").read_text())
    frame = pd.read_pickle(args.private_dir / "matched_frame.pkl")
    frame["obs_id"] = frame.obs_id.astype(str)
    counts = read_head_totals(args.private_dir / "vulgare_heads.csv.gz")
    frame = frame.join(counts, on="obs_id", validate="many_to_one")
    assert frame.heads.notna().all()
    coef, samples = [], []
    for panel in GROUPS:
        rows, counts = analyse(panel, frame[frame.panel.eq(panel)], centers[panel], args.table_dir)
        coef.extend(rows)
        samples.extend(counts)
    args.out.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(coef).to_csv(args.out / "figure5_colour_sensitivity_coefficients.csv", index=False)
    pd.DataFrame(samples).to_csv(args.out / "figure5_colour_sensitivity_support.csv", index=False)
    print(pd.DataFrame(coef).query("trait=='chroma'").to_string(index=False))


if __name__ == "__main__":
    main()
