"""Pre-effect spatial support audit for ITV–niche structure. Aggregate only."""
from __future__ import annotations

import argparse
import hashlib
import io
import json
import os
from pathlib import Path
from zipfile import ZipFile

import numpy as np
import pandas as pd

SEED = "azami-itv-niche-support-v1"
MIN_TAXA = 25
MIN_BLOCKS = 2
MIN_CELLS = 2
MIN_RECORDS = 4
FIXED_DEPTH = MIN_BLOCKS * MIN_CELLS * MIN_RECORDS


def half(kind, *items):
    # Distinct domains; stable JSON serialization, no built-in hash or random salt.
    raw = json.dumps([SEED, kind, *map(str, items)], separators=(",", ":"),
                     ensure_ascii=False).encode("utf-8")
    return hashlib.sha256(raw).digest()[0] & 1


def spatial_index(d):
    q = d[["obs_id", "accepted_key", "latitude", "longitude", "user_id"]].copy()
    assert q.obs_id.notna().all() and q.obs_id.is_unique
    assert q.accepted_key.notna().all()
    assert q.latitude.between(-90, 90).all() and q.longitude.between(-180, 180).all()
    # Same grid origin as S1. Derive coarse grid from fine grid for nesting.
    xy = np.floor(q[["latitude", "longitude"]].to_numpy(float) + [90., 180.]).astype(int)
    q["cell_y"], q["cell_x"] = xy.T
    q["block_y"], q["block_x"] = (xy // 5).T
    k = ["accepted_key", "block_y", "block_x"]
    b = q[k].drop_duplicates().copy()
    b["side"] = [half("taxon_block", *x) for x in b.itertuples(index=False, name=None)]
    q = q.merge(b, on=k, how="left", validate="many_to_one")
    assert len(q) == len(d) and q.obs_id.is_unique
    # Observer-disjoint sensitivity: globally assign every known observer to a
    # single side; keep only agreement with the frozen geographic assignment.
    users = q.user_id.dropna().unique()
    h = {u: half("observer", u) for u in users}
    q["observer_side"] = q.user_id.map(h)
    return q


def support(q, labels, mode):
    all_keys = pd.Index(sorted(labels))
    x = q if mode == "geography" else q.loc[q.observer_side.eq(q.side)]
    k = ["accepted_key", "side", "block_y", "block_x"]
    c = x.groupby(k + ["cell_y", "cell_x"], sort=True).size().rename("records").reset_index()
    c = c.loc[c.records >= MIN_RECORDS].copy()
    b = c.groupby(k, sort=True).agg(cells=("records", "size"),
                                      records=("records", "sum")).reset_index()
    b = b.loc[b.cells >= MIN_CELLS]
    z = b.groupby(["accepted_key", "side"], sort=True).agg(
        blocks=("cells", "size"), cells=("cells", "sum"), records=("records", "sum"))
    idx = pd.MultiIndex.from_product([all_keys, [0, 1]], names=["accepted_key", "side"])
    z = z.reindex(idx, fill_value=0)
    n = z.blocks.unstack("side")
    pass0, pass1 = n[0] >= MIN_BLOCKS, n[1] >= MIN_BLOCKS
    eligible = all_keys[pass0.to_numpy() & pass1.to_numpy()]
    good = set(eligible)
    # Support counts only; no taxon/block/observer identifiers in output.
    e = x.loc[x.accepted_key.isin(good)]
    shared = 0
    for _, g in e.groupby("accepted_key", sort=False):
        u0 = set(g.loc[g.side.eq(0), "user_id"].dropna())
        u1 = set(g.loc[g.side.eq(1), "user_id"].dropna())
        shared += bool(u0 & u1)
        if mode == "geo_observer":
            assert not (u0 & u1)
    groups = {("unmapped", str(t)) if labels[t] == "unmapped"
              else ("section", labels[t]) for t in eligible}
    mapped = sum(labels[t] != "unmapped" for t in eligible)
    ez = z.loc[z.index.get_level_values("accepted_key").isin(good)]
    result = dict(
        mode=mode, input_records=int(len(x)), total_taxa=int(len(all_keys)),
        taxa_side0=int(pass0.sum()), taxa_side1=int(pass1.sum()),
        taxa_both=int(len(eligible)), eligible_records_before_rarefaction=int(ez.records.sum()),
        eligible_blocks=int(ez.blocks.sum()), eligible_cells=int(ez.cells.sum()),
        fixed_records_per_half=FIXED_DEPTH,
        mapped_taxa=int(mapped), section_or_unmapped_taxon_groups=int(len(groups)),
        eligible_taxa_with_shared_known_observers=int(shared),
        gate=bool(len(eligible) >= MIN_TAXA),
        status="SUPPORT_PASS" if len(eligible) >= MIN_TAXA else "INSUFFICIENT_TAXA")
    assert result["eligible_records_before_rarefaction"] >= 2 * FIXED_DEPTH * len(eligible)
    return result


def selftest():
    # Select 2 blocks on each side by fixed hash; no phenotype/climate values.
    rows = []
    key = "synthetic"
    found = {0: [], 1: []}
    for by in range(2, 32):
        s = half("taxon_block", key, by, 20)
        if len(found[s]) < 2:
            found[s].append(by)
    u = {s: next(str(i) for i in range(100) if half("observer", str(i)) == s)
         for s in (0, 1)}
    for side, bs in found.items():
        assert len(bs) == 2
        for by in bs:
            for off in (0, 1):
                for _ in range(4):
                    rows.append((str(len(rows)), key, -90+5*by+off+.25,
                                 -180+5*20+.25, u[side]))
    d = pd.DataFrame(rows, columns=["obs_id","accepted_key","latitude","longitude","user_id"])
    for mode in ("geography", "geo_observer"):
        a = support(spatial_index(d), {key:"unmapped"}, mode)
        assert (a["taxa_both"], a["eligible_blocks"], a["eligible_cells"],
                a["eligible_records_before_rarefaction"]) == (1, 4, 8, 32)
        assert a["status"] == "INSUFFICIENT_TAXA"
        b = support(spatial_index(d.iloc[1:]), {key:"unmapped"}, mode)
        assert b["taxa_both"] == 0
    a = support(spatial_index(d.sample(frac=1, random_state=8)), {key:"unmapped"}, "geography")
    assert a["taxa_both"] == 1 and a["eligible_records_before_rarefaction"] == 32
    d.loc[:, "user_id"] = u[0]
    a = support(spatial_index(d), {key:"unmapped"}, "geography")
    b = support(spatial_index(d), {key:"unmapped"}, "geo_observer")
    assert a["eligible_taxa_with_shared_known_observers"] == 1 and b["taxa_both"] == 0
    print("PASS fixed nested support, order invariance, depth failure, observer separation", flush=True)


def execute(source, receipt, metadata, out):
    from analysis.v5 import part1_common_scale_bridge as B
    from analysis.v5.part1_section_integration import resolve
    from analysis.v5.part1_section_workflow import MAP
    from analysis.v4.native_introduced_opportunity import (
        decrypt_checked, ORIGINAL_SEALED_SHA, ORIGINAL_SHA, ORIGINAL_AAD)
    d, prov = B.load_source(source, receipt, B.EXTRA)
    assert (len(d), d.accepted_key.nunique()) == (157822, 242)
    raw = pd.read_csv(source, usecols=["obs_id","accepted_key","taxon_name","latitude","longitude"],
                      dtype={"obs_id":str}, low_memory=False)
    q = raw.loc[d.index]
    assert q.obs_id.is_unique and q.obs_id.notna().all()
    np.testing.assert_array_equal(q.accepted_key.to_numpy(), d.accepted_key.to_numpy())
    np.testing.assert_array_equal(q[["latitude","longitude"]].to_numpy(), d[["latitude","longitude"]].to_numpy())
    keys = sorted(d.accepted_key.unique())
    m = pd.read_csv(MAP)
    assert len(m) == 174 and m.species.is_unique
    lab = resolve(raw, keys, dict(zip(m.species, m.scheme+":"+m.section)))
    assert int((lab != "unmapped").sum()) == 100
    labels = dict(zip(keys, lab))
    clear = decrypt_checked(metadata.read_bytes(), os.environ["AZAMI_METADATA_KEY"],
                            ORIGINAL_SEALED_SHA, ORIGINAL_SHA, ORIGINAL_AAD)
    with ZipFile(io.BytesIO(clear)) as archive, archive.open("photo_metadata_merged.csv") as fh:
        users = pd.read_csv(fh, usecols=["obs_id","user_id"],
                            dtype={"obs_id":str,"user_id":str}, low_memory=False)
    users = users.loc[users.obs_id.isin(q.obs_id)].drop_duplicates()
    assert users.obs_id.is_unique, "CONFLICTING_OBSERVER_ID"
    geo = q[["obs_id","accepted_key","latitude","longitude"]].merge(
        users, on="obs_id", how="left", validate="one_to_one", indicator=True)
    assert len(geo) == 157822 and geo.obs_id.is_unique
    x = spatial_index(geo)
    rows = [support(x, labels, mode) for mode in ("geography","geo_observer")]
    report = dict(status="COMPLETE_SUPPORT_AUDIT", aggregate_only=True, effect_estimates=False,
                  design_seed=SEED, source=prov, original_records=len(geo),
                  original_taxa=len(keys), mapped_taxa=int((lab!="unmapped").sum()),
                  observer_metadata_matched=int(geo._merge.eq("both").sum()),
                  known_observer_records=int(geo.user_id.notna().sum()),
                  known_observers=int(geo.user_id.nunique()),
                  min_taxa=MIN_TAXA, min_blocks_per_half=MIN_BLOCKS,
                  min_cells_per_block=MIN_CELLS, min_records_per_cell=MIN_RECORDS,
                  support=rows)
    out.mkdir(parents=True, exist_ok=False)
    (out/"receipt.json").write_text(json.dumps(report, indent=2)+"\n")
    print("ITV_SUPPORT_RECEIPT", json.dumps(report), flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--self-test", action="store_true")
    for name in ("source","receipt","metadata","out"):
        p.add_argument("--"+name, type=Path)
    a = p.parse_args()
    if a.self_test:
        selftest()
    else:
        assert all(getattr(a,n) is not None for n in ("source","receipt","metadata","out"))
        execute(a.source,a.receipt,a.metadata,a.out)
