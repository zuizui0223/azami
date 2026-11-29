"""Fixed-design Figure 5 influence of complete blinded pilot observations.

The private observation-level input has columns obs_id, full_assessable,
archived_cstar and roi_cstar. Only full_assessable observations whose every
originally contributing head was rescored can enter. Each new value replaces
that observation everywhere it appeared in either frozen panel. All other
values, record weights and pairs are held fixed. Tables contain no identifiers.
"""
from pathlib import Path
import argparse
import json

import numpy as np
import pandas as pd

from figure5_colour_sensitivity import GROUPS, TRAITS, fit, frozen_coefficients


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("obs_table", type=Path)
    p.add_argument("--private-dir", type=Path, default=Path("frame_private"))
    p.add_argument("--table-dir", type=Path, default=Path("evidence/azami_journal_figures/data"))
    p.add_argument("--out", type=Path, default=Path("verification10"))
    args = p.parse_args()
    pilot = pd.read_csv(args.obs_table, dtype={"obs_id": str})
    assert not pilot.obs_id.duplicated().any()
    explicit = pilot.full_assessable.astype(str).str.strip().str.lower()
    assert explicit.isin(["true", "false", "0", "1"]).all()
    complete = pilot.loc[explicit.isin(["1", "true"])].set_index("obs_id")
    if not len(complete):
        print("0 fully assessable pilot observations. No substitution fit.")
        return
    assert np.isfinite(complete[["archived_cstar", "roi_cstar"]]).all().all()
    frame = pd.read_pickle(args.private_dir / "matched_frame.pkl")
    frame["obs_id"] = frame.obs_id.astype(str)
    centers = json.loads((args.private_dir / "centers.json").read_text())
    assert complete.index.isin(frame.obs_id).all()
    coef, support = [], []
    for panel, sides in GROUPS.items():
        g = frame[frame.panel.eq(panel)].copy()
        assert not g.obs_id.duplicated().any()
        reference = centers[panel]
        col = reference["columns"][0]
        selected = g.obs_id.isin(complete.index)
        sel = g.loc[selected]
        np.testing.assert_allclose(sel[col], sel.obs_id.map(complete.archived_cstar), rtol=0, atol=1e-9)
        g["pilot_cstar"] = g[col].where(~selected, g.obs_id.map(complete.roi_cstar))
        assert g.pilot_cstar.notna().all()
        ref = frozen_coefficients(panel, args.table_dir)
        base = fit(g, col, reference)
        np.testing.assert_allclose(base, ref, rtol=0, atol=1e-7)
        new = fit(g, "pilot_cstar", reference)
        for group in sides:
            arm = g.loc[g.group.eq(group)]
            edits = arm.loc[arm.obs_id.isin(complete.index)]
            delta = edits.pilot_cstar - edits[col]
            support.append(dict(panel=panel, group=group,
                                original_records=len(arm), total_pairs=arm.pair.nunique(),
                                replaced_observations=len(edits), affected_pairs=edits.pair.nunique(),
                                mean_signed_cstar_change=delta.mean(),
                                median_signed_cstar_change=delta.median(),
                                largest_absolute_cstar_change=delta.abs().max()))
        for j, (trait, term) in enumerate((t, k) for k in ("linear", "quadratic") for t in TRAITS):
            coef.append(dict(panel=panel, trait=trait, term=term, records=len(g),
                             pairs=g.pair.nunique(), replaced_observations=int(selected.sum()),
                             affected_pairs=sel.pair.nunique(), baseline=base[j], updated=new[j],
                             signed_change=new[j]-base[j], absolute_change=abs(new[j]-base[j])))
    args.out.mkdir(exist_ok=True, parents=True)
    pd.DataFrame(coef).to_csv(args.out / "figure5_pilot_influence_coefficients.csv", index=False)
    pd.DataFrame(support).to_csv(args.out / "figure5_pilot_influence_support.csv", index=False)
    print(pd.DataFrame(coef).query("trait=='chroma'").to_string(index=False))


if __name__ == "__main__":
    main()
