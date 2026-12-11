"""Read-only S1 support audit; no draft-release metadata access.

Use identical frozen spatial support rules. Observer sensitivity is available
only when the authenticated S1 table itself contains nonmissing user_id.
No ecological effects, row-level exports or permission escalation.
"""
import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd
from analysis.v5 import itv_niche_support as A


def execute(source, receipt, out):
    from analysis.v5 import part1_common_scale_bridge as B
    from analysis.v5.part1_section_integration import resolve
    from analysis.v5.part1_section_workflow import MAP

    d, prov = B.load_source(source, receipt, B.EXTRA)
    assert (len(d), d.accepted_key.nunique()) == (157822, 242)
    cols = ["obs_id","accepted_key","taxon_name","latitude","longitude"]
    has_user = "user_id" in pd.read_csv(source, nrows=0).columns
    raw = pd.read_csv(source, usecols=cols+(["user_id"] if has_user else []),
                      dtype={"obs_id":str, **({"user_id":str} if has_user else {})},
                      low_memory=False)
    q = raw.loc[d.index].copy()
    assert q.obs_id.is_unique and q.obs_id.notna().all()
    np.testing.assert_array_equal(q.accepted_key.to_numpy(), d.accepted_key.to_numpy())
    np.testing.assert_array_equal(q[["latitude","longitude"]].to_numpy(),
                                  d[["latitude","longitude"]].to_numpy())
    keys = sorted(d.accepted_key.unique())
    m = pd.read_csv(MAP)
    assert len(m)==174 and m.species.is_unique
    lab = resolve(raw, keys, dict(zip(m.species, m.scheme+":"+m.section)))
    assert int((lab!="unmapped").sum())==100
    labels = dict(zip(keys, lab))
    if not has_user:
        q["user_id"] = pd.NA
    n_known = int(q.user_id.notna().sum())
    x = A.spatial_index(q)
    geo = A.support(x, labels, "geography")
    if not n_known:
        geo["eligible_taxa_with_shared_known_observers"] = None
    rows = [geo]
    if n_known:
        rows.append(A.support(x, labels, "geo_observer"))
    report = dict(status="COMPLETE_SUPPORT_AUDIT", aggregate_only=True, effect_estimates=False,
                  design_seed=A.SEED, source=prov, original_records=len(q),
                  original_taxa=len(keys), mapped_taxa=int((lab!="unmapped").sum()),
                  observer_source="authenticated_S1_table_only",
                  source_has_user_id=has_user, known_observer_records=n_known,
                  known_observers=int(q.user_id.nunique()),
                  observer_sensitivity_status="evaluated_on_known_users" if n_known else "OBSERVER_METADATA_UNAVAILABLE",
                  min_taxa=A.MIN_TAXA, min_blocks_per_half=A.MIN_BLOCKS,
                  min_cells_per_block=A.MIN_CELLS, min_records_per_cell=A.MIN_RECORDS,
                  support=rows)
    out.mkdir(parents=True, exist_ok=False)
    (out/"receipt.json").write_text(json.dumps(report, indent=2)+"\n")
    print("ITV_SUPPORT_RECEIPT", json.dumps(report), flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    for name in ("source","receipt","out"):
        p.add_argument("--"+name, type=Path, required=True)
    a = p.parse_args()
    execute(a.source,a.receipt,a.out)
