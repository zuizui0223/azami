"""Pointwise geographic uncertainty by the original panel-specific covariance rules.

Validates original 95% interval endpoints before calculating unadjusted intervals
on each sensitivity cohort. No adjusted P or interval on the coefficient change.
"""
from pathlib import Path
import json
import numpy as np
import pandas as pd
from scipy.stats import t
from analysis.v5.part2_matched_continuous import dyadic_cov
from analysis.v5.phenotype_within_species_enrichment import group_sums
from figure5_colour_sensitivity import GROUPS, MODELS, TRAITS, fit, read_head_totals

private = Path("frame_private")
out = Path("verification10")
sources = Path("evidence/azami_journal_figures/data")
centers = json.loads((private / "centers.json").read_text())
frame = pd.read_pickle(private / "matched_frame.pkl")
frame["obs_id"] = frame.obs_id.astype(str)
# Original project geographic dependence uses 20-degree blocks from 1-degree cell IDs.
wild = pd.read_pickle(private / "wild_climate.pkl")
geo = wild.loc[wild.obs_id.astype(str).isin(frame.obs_id), ["obs_id", "latitude", "longitude"]].copy()
geo["obs_id"] = geo.obs_id.astype(str)
i = np.minimum(179, np.floor(geo.latitude + 90)).astype(int)
j = np.floor((geo.longitude + 180) % 360).astype(int)
geo["region"] = (i // 20) * 18 + j // 20
frame = frame.merge(geo[["obs_id", "region"]], on="obs_id", validate="many_to_one", how="left")
assert frame.region.notna().all()
frame = frame.join(read_head_totals(private / "vulgare_heads.csv.gz"), on="obs_id", validate="many_to_one")
intervals = []
for panel in GROUPS:
    original = frame.loc[frame.panel.eq(panel)].copy()
    ref = centers[panel]
    col = ref["columns"][0]
    surv = original[original.retained_median.notna()]
    pairs_ok = surv.groupby("pair").side.nunique().eq(2)
    retained = surv[surv.pair.isin(pairs_ok.index[pairs_ok])]
    for model, data, colour in zip(MODELS, (original, retained, retained), (col, col, "retained_median")):
        beta, scores, h, pairs = fit(data, colour, ref, return_scores=True)
        assert data.groupby(["side", "pair"]).region.nunique().eq(1).all()
        ends = data.groupby(["side", "pair"]).region.first().unstack("side").reindex(pairs).astype(int)
        left, right = ends[0].to_numpy(), ends[1].to_numpy()
        if panel == "5a":
            cov, df = dyadic_cov(scores, h, left, right)
        else:
            np.testing.assert_equal(left, right)
            n = len(np.unique(left))
            summed = group_sums(scores, left)
            inv = np.linalg.inv(h)
            cov = inv @ (summed.T @ summed) @ inv * n / (n - 1)
            df = n - 1
        for k, (trait, term) in enumerate((a, b) for b in ("linear", "quadratic") for a in TRAITS):
            se = np.sqrt(cov[k, k]) if cov[k, k] > 0 else np.nan
            half = t.ppf(.975, df) * se
            intervals.append(dict(panel=panel, model=model, trait=trait, term=term,
                                  n_pairs=len(pairs), n_regions_left=len(np.unique(left)),
                                  n_regions_right=len(np.unique(right)), df=df, coef=beta[k],
                                  se=se, lower=beta[k]-half, upper=beta[k]+half,
                                  min_full_covariance_eigenvalue=np.linalg.eigvalsh(cov).min()))
result = pd.DataFrame(intervals)
for panel in GROUPS:
    if panel == "5a":
        published = pd.read_csv(sources / "matched_range" / "coefficients.csv")
    else:
        published = pd.read_csv(sources / "novel_climate" / "continuous_coefficients.csv")
        published = published.loc[published.definition.eq("native_core95")].rename(columns={"lo":"lower", "hi":"upper"})
        published["term"] = published.term.replace({"directional":"linear"})
    published = published.loc[published.species.eq("Cirsium vulgare")]
    baseline = result.loc[result.panel.eq(panel) & result.model.eq(MODELS[0])]
    joined = baseline.merge(published, on=["trait", "term"], validate="one_to_one", suffixes=("", "_published"))
    assert len(joined) == 6
    for stat in ("lower", "upper", "se"):
        np.testing.assert_allclose(joined[stat], joined[stat+"_published"], atol=1e-8, rtol=0, equal_nan=True)
result.to_csv(out / "figure5_colour_sensitivity_pointwise_intervals.csv", index=False)
print(result.query("trait=='chroma' and term=='quadratic'").to_string(index=False))
